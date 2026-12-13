# PMBlur-Now (started 7 Dec 2026)

Step (b) of the Gaia blur paper: blur star counts **per proper-motion bin** to recover the sparse
open clusters that plain blurred counts miss (BlurDiag: 2-8% of sparse clusters found).

- Input: D:\Gaia_Hsm\G3_36 (read-only). Uses stars with G < 19 for the proper-motion cube.
- Parallax slices: far 0.10-0.33 mas, mid 0.33-1.0 mas, near > 1.0 mas; 32 x 32 pm bins each
  (bin width 0.5 / 0.75 / 1.5 mas/yr).
- Detection: same blur + difference-of-Gaussians idea as BlurDiag, Poisson z, background 5x the
  kernel; scales 10', 20' (far, mid) and 20', 40' (near).
- Comparison: counts-only z with the identical definition, identical control positions.
- Also saves mag_counts.npy (counts in G < 17, 17-18.5, 18.5-19.5, > 19.5) for the dust-distance test.

Runs alongside G3_FillSouth-Now: cells the download finishes are re-read automatically; pass 2 starts
when the download is finished (or its log has been silent for 3 h).

Run: double-click run_pmblur.bat (resumable). Log: out\pm_blur.log. Result: out\REPORT.md.
Disk: about 15 GB in out\cube.
