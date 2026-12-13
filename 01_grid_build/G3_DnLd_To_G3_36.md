# G3_DnLd → G3_36 — local note and merge plan

## Data locations (authoritative on this machine)

| Tree | Path | Role |
|------|------|------|
| **Main grid** | `F:\G3_36` | Downloaded and **organized** Gaia star data: `X000`–`X359` / `Y000`–`Y179`, ten‑arcminute patches `{sx}_{sy}.csv`. |
| **Downloads / staging** | `F:\G3_DnLd` | **Auxiliary** Gaia data: downloaded, **not** in the final grid layout (chunk CSVs, checkpoints, blank-bin lists from download pipelines). |

**Goal:** merge everything that belongs on the sky from **`F:\G3_DnLd`** into **`F:\G3_36`**, with deduplication by `source_id` and the same RA/Dec → patch mapping as the rest of this codebase.

**Project folder (code + reports):** `F:\G3_Code\G3_DnLd2G3_36\` — run **`stats_input.py`** first (writes JSON under `reports\`), then **`merge_to_36.py`** when satisfied.

**Same SSD, new PC / new drive letter:** see **`LOCAL_MOVE_SSD_DRIVE_LETTER.md`** (and `blur_port.txt` for blur tiles).

---

## High-level plan

```mermaid
flowchart TD
  subgraph sources["F:\\G3_DnLd"]
    CH["chunk_*.csv\n(Gaia rows: source_id, ra, dec, …)"]
    BL["blank_bins_list.csv\n(optional: intended bins)"]
    CP["checkpoint JSON\n(optional: download progress)"]
  end

  subgraph prep["Prepare / verify"]
    STATS["G3_DnLd2G3_36/stats_input.py\n(JSON report + overlap)"]
    DUP["check_gaia_chunk_duplicate_ids.py\n(optional: chunk quality)"]
    FLT["filter_chunk_csv_only_new.py\n(optional: drop rows already in target patch)"]
  end

  subgraph target["F:\\G3_36"]
    GRID["X###/Y###/{sx}_{sy}.csv"]
  end

  MERGE["merge_to_36.py or\ngaia_black_zone_merge_to_36.py\n--chunks-dir F:\\G3_DnLd\n--g3-36-root F:\\G3_36"]

  CH --> STATS
  CH --> DUP
  CH --> FLT
  FLT --> MERGE
  CH --> MERGE
  MERGE --> GRID

  BL -.->|"compare coverage"| STATS
  CP -.->|"compare progress"| STATS
```

---

## Phased checklist

1. **Inventory (required first)**  
   Use the dedicated folder tool (writes `G3_DnLd2G3_36\reports\stats_input_*.json`):

   ```text
   cd F:\G3_Code
   python G3_DnLd2G3_36\stats_input.py
   ```

   Use `--no-count-chunk-rows` for a faster pass when you only need file counts and byte distribution.

   Legacy equivalent (repo root, no JSON report in `G3_DnLd2G3_36\reports`):

   ```text
   python g3_dnld_g3_36_stats_and_merge.py --g3-36-root F:\G3_36 --dnld-root F:\G3_DnLd
   ```

2. **Quality (optional)**  
   If chunks might contain duplicate `source_id` rows, scan before merge (see `check_gaia_chunk_duplicate_ids.py` in `code_index.md`).

3. **Merge**  
   The canonical writer is **`gaia_black_zone_merge_to_36.py`**: routes each row by RA/Dec to `F:\G3_36\X###\Y###\{sx}_{sy}.csv`, merges headers, **dedupes by `source_id`** (incoming overwrites same id), sorts by `(ra, dec)`, atomic CSV write. Resume via state JSON under the chunks directory.

   **Preferred launcher (same defaults `F:\G3_DnLd` → `F:\G3_36`):**

   ```text
   python G3_DnLd2G3_36\merge_to_36.py --workers 1
   ```

   Direct invocation:

   ```text
   python gaia_black_zone_merge_to_36.py --chunks-dir F:\G3_DnLd --g3-36-root F:\G3_36 --workers 1
   ```

   Or invoke merge through the stats helper (same merger under the hood):

   ```text
   python g3_dnld_g3_36_stats_and_merge.py --g3-36-root F:\G3_36 --dnld-root F:\G3_DnLd --run-merge --merge-workers 1
   ```

   Keep **`--workers 1`** unless the machine has enough RAM for large chunks (merger docstring warns chunks can expand to multiple GB in memory).

4. **Optional: reduce work**  
   If you only want rows not already present in the grid patch, use **`filter_chunk_csv_only_new.py`** (see `code_index.md`) before merge, or merge idempotent rows and rely on overwrite-by-`source_id`.

5. **After merge**  
   Re-run stats or spot-check patches; archive or delete merged `chunk_*.csv` only after you trust backups and state logs (`gaia_black_zone_merge_state.json`, `gaia_black_zone_merge_updates.jsonl` under the chunks dir).

---

## Related scripts (same repo)

| Script | Use |
|--------|-----|
| `G3_DnLd2G3_36/stats_input.py` | **Preferred** pre-merge stats + JSON report under `G3_DnLd2G3_36/reports/`. |
| `G3_DnLd2G3_36/merge_to_36.py` | **Preferred** launcher for `gaia_black_zone_merge_to_36.py` (defaults `F:\` roots). |
| `g3_dnld_g3_36_stats_and_merge.py` | Compare `F:\G3_36` vs `F:\G3_DnLd`; optional `--run-merge`. |
| `gaia_black_zone_merge_to_36.py` | Actual merge of all `chunk_*.csv` under `--chunks-dir` into `--g3-36-root`. |
| `blank_bins_gaia_download.py` | Fills blanks via TAP; defaults elsewhere but pattern is **DnLd staging → merge → G3_36**. |
| `g3_dnld_chunk_star_counts.py` | Per-chunk row counts under a download folder (default in code was `E:\G3_DnLd`; override for `F:\G3_DnLd`). |

---

## Document history

- **2026-05-16** — Added `LOCAL_MOVE_SSD_DRIVE_LETTER.md` (same SSD, new drive letter).
- **2026-05-16** — Added `G3_DnLd2G3_36/` (`stats_input.py`, `merge_to_36.py`, `reports/`).
- **2026-05-16** — Created: fixed paths `F:\G3_36`, `F:\G3_DnLd`, mermaid plan, and pointers to existing Python merge flow.
