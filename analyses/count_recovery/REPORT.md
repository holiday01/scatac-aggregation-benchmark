# Bone-marrow count recovery — report (post hoc, 2026-12-11)

Question: the integer counts of the deposited bone-marrow gene-activity matrix are recovered as x / x_min, which
equals x only if each cell holds a gene with a count of one. Could some cells be recovered at one half or one
third of their counts? The matrix alone cannot show this (x_min cancels in s x / d), so the recovered row sum is
compared with the deposited ATAC fragment count, which does not come from the gene-activity matrix.

Run: `python analyses/count_recovery/check.py` (writes `count_recovery_summary.csv`, `count_recovery_hist.csv`).

Result (69,249 cells):
- Recovered row sum against fragment count: r = 0.988.
- log2 ratio relative to the median ratio: 64,952 cells within ±0.25; 33 cells within ±0.15 of one half
  (−1), 430 within ±0.15 of −0.7 (between), none within ±0.15 of one third (−1.58), 2 below the half band.
  The histogram has one mode and falls off smoothly; there is no separate group at one half or one third.
- The CP10K and log-normalized means do not depend on x_min; the raw mean, pooled CPM and the
  coverage-matched control do.
