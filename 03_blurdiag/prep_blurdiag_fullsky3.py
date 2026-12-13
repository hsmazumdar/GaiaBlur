"""Prepare BlurDiag-Now\\out_fullsky3 (after the round-3 removal of repeated rows): copy dust map,
cluster catalogue and galactic grid from BlurDiag-Now\\out, and the refreshed PMBlur-Now\\out\\counts_full.npy
as counts_grid.npy. Nothing else is changed."""
import shutil
from pathlib import Path
BD = Path(r"D:\Gaia_Hsm\G3_Code\BlurDiag-Now")
src, dst = BD / "out", BD / "out_fullsky3"
dst.mkdir(exist_ok=True)
for name in ["sfd_ebv_grid.npy", "hunt_reffert_2023_clusters.csv", "galactic_lb.npz"]:
    if not (dst / name).exists():
        shutil.copy2(src / name, dst / name); print("copied", name)
shutil.copy2(Path(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out\counts_full.npy"), dst / "counts_grid.npy")
print("counts_grid.npy <- refreshed PMBlur counts_full.npy; ready:", dst)
