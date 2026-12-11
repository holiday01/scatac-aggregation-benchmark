# Does the gene-activity definition limit accuracy? (diagnosis only)

Frozen 2026-12-02 before any code of this folder was run on data. Follow-up of error_decomposition
(D3 explained about 4 % of the RNA disagreement). Survey and atlas are SEALED and not read.

## Disclosure (what was known)
- The paper reports RNA agreement for the count (body + 2 kb) and weighted matrices in PBMC and brain: PBMC 62-68 % for
  all strategies and models, brain CP10K 0.70 (count) vs 0.74 (weighted). So G1 in brain is not new evidence.
- The previous two tests on these datasets are known (depth calibration NO-GO; error decomposition 0/6 rules).
- PBMC and brain labels come from RNA. All multiome labels are used as given.

## Definitions (same cells, same labels)
- G0 body + 2 kb upstream (the paper's count matrix; baseline)
- G1 distance-weighted (exp(-d/5 kb) within 100 kb, full weight in the body; the paper's "weighted" matrix)
- G2 promoter only: TSS +- 1 kb
- G3 gene body only (no upstream)
- G4 peak links, supervised upper bound: for each gene, peaks within 100 kb of the TSS, weight = Pearson r of
  log1p(peak CP10K) and log1p(RNA CP10K) across training metacells (about 50 cells, grouped at random within type), only
  r > 0.1; gene activity = weighted sum of the type's peak CPM. Learned on a random half of the cells, evaluated on the
  other half against RNA of that half only (5 random stratified splits). G0-G3 are evaluated on the same test halves.
- Built from fragments with snapatac2 make_gene_matrix for HCC, COAD, PBMC, brain (G2, G3 new, G0 and G1 exist). NSCLC
  and bone marrow have peaks only: peak overlap windows with the same geometry; bone marrow baseline is the
  peak-based G0 (the deposited Signac matrix is shown for reference).
- For each dataset the same gene set is used for every definition: genes present in RNA (detected in >= 1 % of cells)
  and with a non-zero column in all of G0-G3 (intersection; weighted matrix protein-coding genes only).
- NSCLC and bone marrow windows are computed on peak intervals (not bins), so they approximate the fragment-based ones.

## Methods, metrics
Pooled CPM = decision method (less variable than CP10K in D1); CP10K reported. RNA-consistency (argmax of the type
profile over informative genes; informative genes and RNA reference = paper's definitions, RNA CP10K mean of all cells);
held-out marker recovery for HCC, COAD, NSCLC (panel genes present in all definitions) and PBMC, brain. Paired gene-level
bootstrap (2000) for differences between definitions.

## Decision rule (written before running)
Definition D in {G1, G2, G3} is BETTER than G0 if, under pooled CPM:
 (1) RNA-consistency gain >= 0.03 with paired bootstrap CI lower bound > 0 in at least 2 of the 3 multiome sets, and
 (2) the summed number of correct dev markers (HCC + COAD + NSCLC, same panel genes for all definitions) is
     >= 0.98 of G0's.
If more than one definition is BETTER, the one with the largest mean gain is taken. Otherwise "no definition is better".
HEADROOM (supervised upper bound, not an option to adopt): G4 is better than the best of G0-G3 on the held-out half by
>= 0.03 (mean over 5 splits, CI lower bound > 0) in at least 2 of 3 multiome sets -> "a learned link has room"; otherwise no room.
Thresholds 0.03 and 0.98 were chosen before running and are tied to the size of differences that would matter for the
paper's read-outs; results just under a threshold are reported as such.

## Outcomes to report
Table of RNA-consistency (PBMC, brain, bone marrow) and dev markers per definition, gains with CIs, marker sum; G4 headroom;
conclusion. Contradicting results as prominent as supporting ones. Seeds 0-4 (G4 splits 0-4).

## Changes after freezing
(none)
- 2026-12-03, correction of fact after the verdict: NSCLC was described as having peaks only; GEO GSE270148 also deposits fragment files, which were not used. GSE194122 deposits no fragment files on GEO (checked). Nothing was rerun.
