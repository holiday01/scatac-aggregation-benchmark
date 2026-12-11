# Tie sensitivity of the top share (post hoc, 2026-12-11)

**Question.** Every read-out assigns a gene to the cell type holding its maximum with `numpy.argmax`,
which breaks exact ties by the first type in the sorted list of type names. Does that rule move any
reported top share, modal type or agreement with RNA?

**Design (decided after the results; not pre-registered).** For every matrix and strategy whose top
share the article reports, count the expressed genes whose maximum is shared exactly by two or more
types, and recompute the top share (a) fractionally, each tied type receiving 1/m of the gene, and
(b) excluding tied genes. Matrices, labels, filters and aggregation functions are those of the
scripts that produced the article's tables: the six cancer-associated matrices and the negative
control (`tools/benchmark_aggregation.py`), the 52 matrices of the 26 non-tumor tissues
(`analyses/normal_tissues/02_benchmark_catlas.py`), the ten-donor bone-marrow matrix
(`analyses/normal_tissues/06_benchmark_bmmc.py`, with per-gene agreement with RNA on the 856
RNA-informative genes) and the nine survey matrices (`tools/aggregation_checks.py`).

**Reproduction.** `validate.py` compares the first-type top shares with the article's tables: all
deterministic strategies agree exactly (69 matrices, 0 difference), the bone-marrow agreement with RNA
agrees exactly, and the coverage-matched control, which draws its own thinning here, agrees within
0.0031.

**Result.**
| | matrix-strategy pairs | tied genes, max | top share moved, max | modal type changed |
|---|---|---|---|---|
| raw, z-scaled, log-normalized, pooled CPM, CP10K (and the deposited bone-marrow mean) | 337 over 69 matrices | 0.52 % (raw mean, non-tumor tissues); 0 for the three normalized strategies | 0.15 percentage points | never |
| coverage-matched control (thinned integer counts) | 39 | 2.3 % | 1.3 percentage points | never |

None of the 856 RNA-informative bone-marrow genes had a tied maximum under any strategy, so the
agreement with RNA (0.23 raw mean, 0.54 CP10K mean and pooled CPM) is unaffected.

**Conclusion.** The first-type rule does not affect any reported top share, modal type or agreement
with RNA; ties arise almost only where thinning leaves small integer counts.

Files: `run.py` (analysis), `validate.py` (reproduction check and summary), `tie_sensitivity.csv`,
`run.log` (cancer, tissues, bone marrow; the survey was run first with the same script). Run with `python analyses/tie_sensitivity/run.py` then `python analyses/tie_sensitivity/validate.py`
from the repository root.
