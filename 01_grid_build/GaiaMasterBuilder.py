import os
import re
import csv
import json
import sys
import time
import math
import traceback
from pathlib import Path

try:
    import numpy as np
except Exception as e:  # pragma: no cover
    raise RuntimeError(
        "Missing dependency: numpy. Install with `pip install numpy`."
    ) from e

try:
    from PIL import Image
except Exception as e:  # pragma: no cover
    raise RuntimeError(
        "Missing dependency: Pillow. Install with `pip install pillow`."
    ) from e

# ============================================================
# Gaia Master Builder
# ============================================================
# Input root example:
#   I:/G3_36
#     X000 ... X359
#       Y000 ... Y179
#         0_0.csv ... 5_5.csv
#
# Each CSV corresponds to a 10' x 10' patch.
#
# Output:
#   1) Density master image   (4320 x 2160)
#   2) Depth   master image   (4320 x 2160)
#
# Includes:
#   - resume/re-entry state
#   - progress log every 30 sec (see PROGRESS_INTERVAL_SEC; override with --progress-interval-sec)
#   - robust CSV parsing
# ============================================================HSM


# -----------------------------
# USER CONFIG (override with CLI or env if your data is not on E:)
# -----------------------------
ROOT_DIR = os.environ.get("GAIAMASTER_ROOT_DIR") or os.environ.get("G3_36_ROOT") or r"E:/G3_36"
OUT_DIR = os.environ.get("GAIAMASTER_OUT_DIR") or r"E:/G3_36_Masters"

# Output names
DENSITY_BMP = "gaia_master_density_asinh.bmp"
DEPTH_BMP = "gaia_master_depth_median.bmp"

# Raw numeric outputs
DENSITY_RAW_NPY = "gaia_master_density_raw.npy"
DEPTH_RAW_NPY = "gaia_master_depth_raw.npy"

# Resume / logs
STATE_JSON = "gaia_master_build_state.json"
LOG_FILE = "gaia_master_build.log"

# Image geometry
W = 4320
H = 2160

# Folder/file conventions
X_COUNT = 360
Y_COUNT = 180
SUB_COUNT = 6  # 0..5 for each axis

# Progress print interval (terminal + gaia_master_build.log)
PROGRESS_INTERVAL_SEC = 30.0

# Depth mode: "median", "mean", "weighted"
DEPTH_MODE = "median"

# Weighted depth needs magnitude if available
MAG_CANDIDATES = [
    "phot_g_mean_mag", "gmag", "g_mag", "mag", "magnitude"
]

PARALLAX_CANDIDATES = [
    "parallax", "plx", "parallax_mas"
]

# Parallax filtering
MIN_PARALLAX_MAS = 0.05   # ignore too-small or invalid parallaxes
MAX_DISTANCE_PC = 100000  # clamp huge values for stability

# Density mapping
DENSITY_STRETCH = "asinh"   # "log" or "asinh"
DEPTH_STRETCH = "asinh"     # "log" or "asinh"

# Percentile clipping for image rendering
LOW_PERCENTILE = 1.0
HIGH_PERCENTILE = 99.8

# Save state every N completed XY folders
SAVE_STATE_EVERY = 10


# ============================================================
# Utility / Logging
# ============================================================

def ensure_dir(path: str):
    os.makedirs(path, exist_ok=True)


def _drive_available(path: str) -> bool:
    """False if path is on a Windows drive letter that is not mounted."""
    drive = os.path.splitdrive(path)[0]
    if not drive:
        return True
    return os.path.exists(drive + os.sep)


def now_str():
    return time.strftime("%Y-%m-%d %H:%M:%S")


class Logger:
    def __init__(self, log_path):
        self.log_path = log_path
        ensure_dir(str(Path(log_path).parent))

    def write(self, msg):
        line = f"[{now_str()}] {msg}"
        # flush=True: background / non-TTY runs buffer stdout; log file still grew line-by-line.
        print(line, flush=True)
        with open(self.log_path, "a", encoding="utf-8") as f:
            f.write(line + "\n")


logger = None


# ============================================================
# State Handling
# ============================================================

def state_path():
    return os.path.join(OUT_DIR, STATE_JSON)


def log_path():
    return os.path.join(OUT_DIR, LOG_FILE)


def save_state(state, density_raw, depth_raw):
    tmp_state = dict(state)
    tmp_state["last_saved"] = now_str()

    with open(state_path(), "w", encoding="utf-8") as f:
        json.dump(tmp_state, f, indent=2)

    np.save(os.path.join(OUT_DIR, DENSITY_RAW_NPY), density_raw)
    np.save(os.path.join(OUT_DIR, DEPTH_RAW_NPY), depth_raw)


def load_state():
    st_path = state_path()
    density_path = os.path.join(OUT_DIR, DENSITY_RAW_NPY)
    depth_path = os.path.join(OUT_DIR, DEPTH_RAW_NPY)

    if os.path.exists(st_path) and os.path.exists(density_path) and os.path.exists(depth_path):
        with open(st_path, "r", encoding="utf-8") as f:
            state = json.load(f)

        density_raw = np.load(density_path)
        depth_raw = np.load(depth_path)

        return state, density_raw, depth_raw

    # fresh
    state = {
        "root_dir": ROOT_DIR,
        "out_dir": OUT_DIR,
        "width": W,
        "height": H,
        "depth_mode": DEPTH_MODE,
        "completed_xy": [],
        "total_xy_done": 0,
        "started": now_str(),
        "last_saved": None
    }
    density_raw = np.zeros((H, W), dtype=np.float32)
    depth_raw = np.full((H, W), np.nan, dtype=np.float32)
    return state, density_raw, depth_raw


def completed_set_from_state(state):
    return set(state.get("completed_xy", []))


# ============================================================
# Path Helpers
# ============================================================

x_pat = re.compile(r"^X(\d{3})$")
y_pat = re.compile(r"^Y(\d{3})$")
csv_pat = re.compile(r"^([0-5])_([0-5])\.csv$", re.IGNORECASE)


def xy_key(xi, yi):
    return f"X{xi:03d}.Y{yi:03d}"


def pixel_xy_from_folder_and_sub(xi, yi, sx, sy):
    """
    X axis: 360 deg * 12 = 4320
    Y axis: 180 deg * 12 = 2160

    For each 1x1 degree cell:
      6x6 CSV blocks, each block = 10' x 10'
      Each CSV -> 2x2 pixels in 4320x2160 output
      because 1 degree = 12 pixels total, but only 6 subdivisions
    """
    px0 = xi * 12 + sx * 2
    py0 = yi * 12 + sy * 2
    return px0, py0


# ============================================================
# CSV Parsing
# ============================================================

def find_first_matching_index(header, candidates):
    lower = [h.strip().lower() for h in header]
    for cand in candidates:
        cand_l = cand.lower()
        for i, h in enumerate(lower):
            if h == cand_l:
                return i
    # fallback: contains match
    for cand in candidates:
        cand_l = cand.lower()
        for i, h in enumerate(lower):
            if cand_l in h:
                return i
    return None


def parse_float_safe(v):
    try:
        if v is None:
            return None
        s = str(v).strip()
        if s == "":
            return None
        return float(s)
    except Exception:
        return None


def compute_depth_from_parallax(parallax_mas):
    if parallax_mas is None:
        return None
    if parallax_mas < MIN_PARALLAX_MAS:
        return None
    d = 1000.0 / parallax_mas
    if not np.isfinite(d):
        return None
    if d <= 0:
        return None
    if d > MAX_DISTANCE_PC:
        d = MAX_DISTANCE_PC
    return d


def representative_depth(distances, mags=None, mode="median"):
    if len(distances) == 0:
        return np.nan

    arr = np.asarray(distances, dtype=np.float64)

    if mode == "median":
        return float(np.median(arr))

    if mode == "mean":
        return float(np.mean(arr))

    if mode == "weighted":
        if mags is None or len(mags) != len(distances):
            return float(np.median(arr))
        weights = []
        for m in mags:
            if m is None or not np.isfinite(m):
                weights.append(1.0)
            else:
                # flux-like weight
                weights.append(10.0 ** (-0.4 * m))
        w = np.asarray(weights, dtype=np.float64)
        sw = np.sum(w)
        if sw <= 0 or not np.isfinite(sw):
            return float(np.median(arr))
        return float(np.sum(arr * w) / sw)

    return float(np.median(arr))


def process_csv(csv_path):
    """
    Returns:
      count, representative_depth
    """
    count = 0
    distances = []
    mags = []

    with open(csv_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.reader(f)
        try:
            header = next(reader)
        except StopIteration:
            return 0, np.nan

        p_idx = find_first_matching_index(header, PARALLAX_CANDIDATES)
        m_idx = find_first_matching_index(header, MAG_CANDIDATES)

        for row in reader:
            if not row:
                continue
            count += 1

            if p_idx is not None and p_idx < len(row):
                p = parse_float_safe(row[p_idx])
                d = compute_depth_from_parallax(p)
                if d is not None:
                    distances.append(d)
                    if m_idx is not None and m_idx < len(row):
                        mags.append(parse_float_safe(row[m_idx]))
                    else:
                        mags.append(None)

    z = representative_depth(distances, mags=mags, mode=DEPTH_MODE)
    return count, z


# ============================================================
# Image Rendering
# ============================================================

def robust_minmax(arr, finite_mask=None, low_pct=LOW_PERCENTILE, high_pct=HIGH_PERCENTILE):
    if finite_mask is None:
        vals = arr[np.isfinite(arr)]
    else:
        vals = arr[finite_mask]
    if vals.size == 0:
        return 0.0, 1.0
    lo = float(np.percentile(vals, low_pct))
    hi = float(np.percentile(vals, high_pct))
    if hi <= lo:
        hi = lo + 1.0
    return lo, hi


def stretch_to_u8(arr, mode="asinh", finite_mask=None):
    if finite_mask is None:
        finite_mask = np.isfinite(arr)

    out = np.zeros(arr.shape, dtype=np.uint8)
    if not np.any(finite_mask):
        return out

    lo, hi = robust_minmax(arr, finite_mask=finite_mask)

    x = arr.copy()
    x[~finite_mask] = lo
    x = np.clip(x, lo, hi)
    x = (x - lo) / (hi - lo + 1e-12)

    if mode == "log":
        alpha = 100.0
        x = np.log1p(alpha * x) / np.log1p(alpha)
    else:
        alpha = 20.0
        x = np.arcsinh(alpha * x) / np.arcsinh(alpha)

    x = np.clip(x * 255.0, 0, 255)
    out[:] = x.astype(np.uint8)
    return out


def gray_u8_to_rgb_bmp(u8_img, out_path):
    rgb = np.stack([u8_img, u8_img, u8_img], axis=-1)
    # Pillow 13+ deprecates mode= on fromarray; HxWx3 uint8 is inferred as RGB.
    img = Image.fromarray(np.ascontiguousarray(rgb))
    img.save(out_path, format="BMP")


# ============================================================
# Main Build
# ============================================================

def validate_config():
    if W != 4320 or H != 2160:
        raise ValueError(f"Unexpected geometry W={W} H={H} (expected 4320x2160)")

    if X_COUNT <= 0 or Y_COUNT <= 0:
        raise ValueError("X_COUNT and Y_COUNT must be positive")

    if SUB_COUNT != 6:
        raise ValueError("SUB_COUNT must be 6 (0..5)")

    if not os.path.isdir(ROOT_DIR):
        raise FileNotFoundError(
            f"ROOT_DIR does not exist or is not a directory: {ROOT_DIR}\n"
            f"Set --root-dir, or set env GAIAMASTER_ROOT_DIR / G3_36_ROOT, or connect the drive."
        )

    if not _drive_available(OUT_DIR):
        raise FileNotFoundError(
            f"OUT_DIR drive is not available: {OUT_DIR}\n"
            f"Set --out-dir to a writable path (e.g. E:/G3_36_Masters) or set GAIAMASTER_OUT_DIR."
        )

    ensure_dir(OUT_DIR)


def build_masters():
    global logger

    validate_config()
    logger = Logger(log_path())

    logger.write("------------------------------------------------------------")
    logger.write("Gaia master build started")
    logger.write(f"ROOT_DIR = {ROOT_DIR}")
    logger.write(f"OUT_DIR  = {OUT_DIR}")
    logger.write(f"DEPTH_MODE = {DEPTH_MODE}")

    state, density_raw, depth_raw = load_state()
    done_xy = completed_set_from_state(state)

    total_xy = X_COUNT * Y_COUNT
    processed_since_save = 0
    t0 = time.time()
    last_progress = t0
    interrupted = False

    try:
        # Enumerate in deterministic order
        for xi in range(X_COUNT):
            x_name = f"X{xi:03d}"
            x_path = os.path.join(ROOT_DIR, x_name)
            if not os.path.isdir(x_path):
                logger.write(f"WARNING: Missing folder {x_path}")
                continue

            for yi in range(Y_COUNT):
                key = xy_key(xi, yi)
                if key in done_xy:
                    continue

                y_name = f"Y{yi:03d}"
                y_path = os.path.join(x_path, y_name)
                if not os.path.isdir(y_path):
                    logger.write(f"WARNING: Missing folder {y_path}")
                    state["completed_xy"].append(key)
                    state["total_xy_done"] = len(state["completed_xy"])
                    processed_since_save += 1
                    continue

                try:
                    # Process 36 CSVs
                    for sx in range(SUB_COUNT):
                        for sy in range(SUB_COUNT):
                            fn = f"{sx}_{sy}.csv"
                            fp = os.path.join(y_path, fn)

                            if not os.path.exists(fp):
                                count = 0
                                z = np.nan
                            else:
                                count, z = process_csv(fp)

                            px0, py0 = pixel_xy_from_folder_and_sub(xi, yi, sx, sy)

                            # Each CSV corresponds to 2x2 pixels in final image
                            density_raw[py0:py0+2, px0:px0+2] = count
                            depth_raw[py0:py0+2, px0:px0+2] = z

                    state["completed_xy"].append(key)
                    state["total_xy_done"] = len(state["completed_xy"])
                    done_xy.add(key)
                    processed_since_save += 1

                except Exception as e:
                    logger.write(f"ERROR processing {key}: {e}")
                    logger.write(traceback.format_exc())

                now = time.time()
                if now - last_progress >= PROGRESS_INTERVAL_SEC:
                    done = state["total_xy_done"]
                    pct = 100.0 * done / total_xy
                    elapsed = now - t0
                    rate = done / elapsed if elapsed > 0 else 0.0
                    remain = (total_xy - done) / rate if rate > 0 else -1

                    logger.write(
                        f"Progress: {done}/{total_xy} XY folders "
                        f"({pct:.2f}%) | rate={rate:.2f} XY/s | "
                        f"ETA={remain/3600:.2f} h"
                    )
                    last_progress = now

                if processed_since_save >= SAVE_STATE_EVERY:
                    save_state(state, density_raw, depth_raw)
                    logger.write(
                        f"Checkpoint saved. total_xy_done={state['total_xy_done']}"
                    )
                    processed_since_save = 0
    except KeyboardInterrupt:
        interrupted = True
        logger.write("Interrupted by user. Saving checkpoint before exit...")

    save_state(state, density_raw, depth_raw)
    if interrupted:
        logger.write("Checkpoint saved after interruption.")
        return

    logger.write("Final numeric masters saved.")

    write_density_depth_bmps(density_raw, depth_raw, OUT_DIR, logger.write)
    logger.write("Gaia master build completed successfully.")


def write_density_depth_bmps(
    density_raw: np.ndarray,
    depth_raw: np.ndarray,
    out_dir: str,
    log_fn,
) -> tuple[str, str]:
    """Render master BMPs from numeric arrays (same stretch as full build)."""
    density_u8 = stretch_to_u8(
        density_raw,
        mode=DENSITY_STRETCH,
        finite_mask=np.isfinite(density_raw),
    )
    density_bmp_path = os.path.join(out_dir, DENSITY_BMP)
    gray_u8_to_rgb_bmp(density_u8, density_bmp_path)
    log_fn(f"Density BMP saved: {density_bmp_path}")

    depth_mask = np.isfinite(depth_raw)
    depth_u8 = stretch_to_u8(
        depth_raw,
        mode=DEPTH_STRETCH,
        finite_mask=depth_mask,
    )
    depth_bmp_path = os.path.join(out_dir, DEPTH_BMP)
    gray_u8_to_rgb_bmp(depth_u8, depth_bmp_path)
    log_fn(f"Depth BMP saved: {depth_bmp_path}")
    return density_bmp_path, depth_bmp_path


def population_stats_from_npy(out_dir: str) -> dict:
    """
    Summarize star counts embedded in gaia_master_density_raw.npy.
    Total rows ≈ sum(density_raw)/4 (each 10' patch count is replicated 2x2).
    """
    density_path = os.path.join(out_dir, DENSITY_RAW_NPY)
    depth_path = os.path.join(out_dir, DEPTH_RAW_NPY)
    if not os.path.isfile(density_path):
        raise FileNotFoundError(f"Missing {density_path}")
    d = np.load(density_path)
    depth = np.load(depth_path) if os.path.isfile(depth_path) else None
    total_rows = float(np.sum(d)) / 4.0
    return {
        "density_shape": tuple(int(x) for x in d.shape),
        "estimated_total_star_rows": int(round(total_rows)),
        "pixels_count_gt0_pct": 100.0 * float((d > 0).mean()),
        "pixels_count_eq0_pct": 100.0 * float((d == 0).mean()),
        "max_stars_one_patch": int(np.max(d)),
        "depth_finite_pct": None
        if depth is None
        else 100.0 * float(np.isfinite(depth).mean()),
    }


def render_bmps_from_checkpoint(out_dir: str) -> None:
    """Rewrite BMPs from saved .npy only (seconds; no G3_36 CSV scan)."""
    density_path = os.path.join(out_dir, DENSITY_RAW_NPY)
    depth_path = os.path.join(out_dir, DEPTH_RAW_NPY)
    if not os.path.isfile(density_path) or not os.path.isfile(depth_path):
        raise FileNotFoundError(
            f"Need both {DENSITY_RAW_NPY} and {DEPTH_RAW_NPY} under {out_dir}"
        )
    density_raw = np.load(density_path)
    depth_raw = np.load(depth_path)
    lg = Logger(os.path.join(out_dir, LOG_FILE))

    def _log(msg: str) -> None:
        lg.write(msg)

    _log("------------------------------------------------------------")
    _log("render_bmps_from_checkpoint: loading .npy and writing BMPs")
    write_density_depth_bmps(density_raw, depth_raw, out_dir, _log)
    _log("Done.")


def parse_args(argv=None):
    import argparse

    p = argparse.ArgumentParser(description="Build Gaia density/depth master images.")
    p.add_argument(
        "--root-dir",
        default=ROOT_DIR,
        help="Input root directory (contains X000..X359). Default: env GAIAMASTER_ROOT_DIR / G3_36_ROOT, else E:/G3_36.",
    )
    p.add_argument(
        "--out-dir",
        default=OUT_DIR,
        help="Output directory for masters/logs/state. Default: env GAIAMASTER_OUT_DIR, else E:/G3_36_Masters.",
    )
    p.add_argument("--depth-mode", default=DEPTH_MODE, choices=["median", "mean", "weighted"])
    p.add_argument("--progress-interval-sec", type=float, default=PROGRESS_INTERVAL_SEC)
    p.add_argument("--save-state-every", type=int, default=SAVE_STATE_EVERY)
    p.add_argument("--x-count", type=int, default=X_COUNT)
    p.add_argument("--y-count", type=int, default=Y_COUNT)
    p.add_argument(
        "--max-xy",
        type=int,
        default=None,
        help="Sanity-run limiter: stop after processing N XY folders (regardless of total grid).",
    )
    p.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate config/state and enumerate folders, but do not read CSVs or write outputs.",
    )
    p.add_argument(
        "--rebuild",
        action="store_true",
        help=(
            "Delete checkpoint state + raw .npy in --out-dir and recompute the full grid from "
            "scratch (needed after G3_36 content changes; otherwise resume reuses old totals)."
        ),
    )
    p.add_argument(
        "--stats-only",
        action="store_true",
        help="Print population summary from gaia_master_density_raw.npy and exit.",
    )
    p.add_argument(
        "--render-bmp-only",
        action="store_true",
        help=(
            "Load saved .npy masters in --out-dir and rewrite the two BMPs only (fast). "
            "Use after --rebuild full pass or to refresh images without rescanning G3_36."
        ),
    )
    return p.parse_args(argv)


def apply_args(args):
    global ROOT_DIR, OUT_DIR, DEPTH_MODE, PROGRESS_INTERVAL_SEC, SAVE_STATE_EVERY, X_COUNT, Y_COUNT

    ROOT_DIR = args.root_dir
    OUT_DIR = args.out_dir
    DEPTH_MODE = args.depth_mode
    PROGRESS_INTERVAL_SEC = float(args.progress_interval_sec)
    SAVE_STATE_EVERY = int(args.save_state_every)
    X_COUNT = int(args.x_count)
    Y_COUNT = int(args.y_count)


if __name__ == "__main__":
    try:
        args = parse_args()
        apply_args(args)

        if args.stats_only:
            st = population_stats_from_npy(OUT_DIR)
            print(json.dumps(st, indent=2), flush=True)
            print(
                "\nNote: estimated_total_star_rows is sum of per-patch row counts (each source "
                "in one patch). Full Gaia DR3 is ~1.8e9 sources; G3_36 holds your tiled subset.",
                flush=True,
            )
            if not args.render_bmp_only:
                raise SystemExit(0)

        if args.render_bmp_only:
            ensure_dir(OUT_DIR)
            render_bmps_from_checkpoint(OUT_DIR)
            print(
                f"[{now_str()}] BMPs updated from checkpoint .npy under {OUT_DIR}",
                flush=True,
            )
            raise SystemExit(0)

        if args.dry_run:
            validate_config()
            print(f"[{now_str()}] DRY RUN OK", flush=True)
            print(f"ROOT_DIR = {ROOT_DIR}", flush=True)
            print(f"OUT_DIR  = {OUT_DIR}", flush=True)
            print(
                f"X_COUNT={X_COUNT} Y_COUNT={Y_COUNT} SUB_COUNT={SUB_COUNT} W={W} H={H}",
                flush=True,
            )
        else:
            if args.max_xy is None:
                if args.rebuild:
                    for fn in (STATE_JSON, DENSITY_RAW_NPY, DEPTH_RAW_NPY):
                        p = os.path.join(OUT_DIR, fn)
                        if os.path.exists(p):
                            try:
                                os.remove(p)
                            except OSError as e:
                                print(f"[{now_str()}] WARN could not remove {p}: {e}", flush=True)
                build_masters()
            else:
                # Temporary override: stop after N XY folders for sanity checks.
                validate_config()
                logger = Logger(log_path())
                logger.write("------------------------------------------------------------")
                logger.write("Gaia master build started (max-xy mode)")
                logger.write(f"max_xy = {args.max_xy}")

                state, density_raw, depth_raw = load_state()
                done_xy = completed_set_from_state(state)

                processed = 0
                t0 = time.time()
                last_progress = t0
                stop_early = False

                try:
                    for xi in range(X_COUNT):
                        if processed >= args.max_xy:
                            stop_early = True
                            break

                        x_name = f"X{xi:03d}"
                        x_path = os.path.join(ROOT_DIR, x_name)
                        if not os.path.isdir(x_path):
                            logger.write(f"WARNING: Missing folder {x_path}")
                            continue

                        for yi in range(Y_COUNT):
                            if processed >= args.max_xy:
                                stop_early = True
                                break

                            key = xy_key(xi, yi)
                            if key in done_xy:
                                continue

                            y_name = f"Y{yi:03d}"
                            y_path = os.path.join(x_path, y_name)
                            if not os.path.isdir(y_path):
                                logger.write(f"WARNING: Missing folder {y_path}")
                                state["completed_xy"].append(key)
                                state["total_xy_done"] = len(state["completed_xy"])
                                processed += 1
                                continue

                            try:
                                for sx in range(SUB_COUNT):
                                    for sy in range(SUB_COUNT):
                                        fn = f"{sx}_{sy}.csv"
                                        fp = os.path.join(y_path, fn)

                                        if not os.path.exists(fp):
                                            count = 0
                                            z = np.nan
                                        else:
                                            count, z = process_csv(fp)

                                        px0, py0 = pixel_xy_from_folder_and_sub(xi, yi, sx, sy)
                                        density_raw[py0:py0+2, px0:px0+2] = count
                                        depth_raw[py0:py0+2, px0:px0+2] = z

                                state["completed_xy"].append(key)
                                state["total_xy_done"] = len(state["completed_xy"])
                                done_xy.add(key)
                                processed += 1

                            except Exception as e:
                                logger.write(f"ERROR processing {key}: {e}")
                                logger.write(traceback.format_exc())
                                processed += 1

                            now = time.time()
                            if now - last_progress >= PROGRESS_INTERVAL_SEC:
                                elapsed = now - t0
                                rate = processed / elapsed if elapsed > 0 else 0.0
                                logger.write(
                                    f"Progress: processed={processed}/{args.max_xy} | rate={rate:.2f} XY/s"
                                )
                                last_progress = now
                finally:
                    save_state(state, density_raw, depth_raw)
                    if stop_early:
                        logger.write(
                            f"Stopped early after processed={processed}/{args.max_xy}. State saved."
                        )
    except Exception as ex:
        tb = traceback.format_exc()
        if _drive_available(OUT_DIR):
            try:
                ensure_dir(OUT_DIR)
                logger = Logger(log_path())
                logger.write(f"FATAL ERROR: {ex}")
                logger.write(tb)
            except OSError:
                print(f"FATAL ERROR: {ex}\n{tb}", file=sys.stderr, flush=True)
                print(
                    f"Could not create or write OUT_DIR={OUT_DIR!r}.",
                    file=sys.stderr,
                    flush=True,
                )
        else:
            print(f"FATAL ERROR: {ex}\n{tb}", file=sys.stderr, flush=True)
            print(
                f"OUT_DIR drive is not mounted ({OUT_DIR!r}). "
                f"Pass --root-dir and --out-dir (e.g. E:/G3_36 and E:/G3_36_Masters).",
                file=sys.stderr,
                flush=True,
            )
        raise