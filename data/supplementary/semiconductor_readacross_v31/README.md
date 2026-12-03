# Manuscript supplementary materials — semiconductor read-across v3.1

**Snapshot:** 2026-12-03. Study of motif-informed few-shot read-across and adaptive applicability-domain (AD) screening for data-poor industrial chemicals. Research-stage supplement, not a published paper, validated safety classifier, or regulatory read-across dossier.

## Reproduction status

| Level | Availability | Scope |
|---|---|---|
| A: independent result audit | **Public and tested** | S01–S09 + verify_public.py. Recompute key AUC/AP/AP-N, all 252 minority-pair AUC summaries, 32-draw comparison and fixed-panel metrics without RDKit or trained weights. Selective counts checked arithmetically, not re-calibrated. |
| B: replay from prepared molecular inputs | **Complete archive verified; public deposit pending rights review** | Exact historical 61 files, plus frozen code and the recorded environment. All 61/61 frozen files in the author-supplied archive have now been verified. See [REPLAY_VERIFICATION.json](REPLAY_VERIFICATION.json) and [DATA_RIGHTS_REVIEW.md](DATA_RIGHTS_REVIEW.md). pack_replay.py validates, exports and restores the exact prepared-input bundle without rewriting prior experiments. |
| C: reconstruct from original source databases | **Not yet publicly reproducible** | Requires original source snapshots, data-use terms, label-review/exclusion records and upstream v20/v21/v24 artifacts. Earlier model re-training also needs its own original environment/checkpoints. Do not represent A or B as C. |

The repository was already public. Directly published materials are aggregate and rank-level derived research outputs with CAS/SMILES removed, not the original third-party source files. Data rights and code license must be confirmed by the authors before broad redistribution; no new third-party license has been asserted here.

## Quick audit / 바로 검증하기

From repository root, Python 3.11+ (standard library only; tested on the submitted-file-derived snapshot):
```powershell
python data/supplementary/semiconductor_readacross_v31/verify_public.py
python data/supplementary/semiconductor_readacross_v31/verify_public.py --csv reproduced_rank_metrics.csv
```
First command prints PUBLIC AUDIT OK. Second writes a new 545-row CSV of valid AUC/AP/AP-N calculations for all/Morgan AD<0.4/Morgan AD>=0.4 across 239 contexts. It refuses to overwrite an existing CSV.

## Supplementary tables and sufficient data

| File | Contents / source |
|---|---|
| S01_rank_results.csv | v30 cv_rank_summary.csv projection: all and AD<0.4; 5 predictors × 3 fractions × 2 bands |
| S02_generic_controls.csv | v31 generic_comparison.csv; all 9 fraction/band comparisons |
| S03_negative_pair_results.csv | Re-aggregation of v31 negative_pair_metrics.csv over 252 contexts per predictor and band |
| S04_selective_counts.csv | v30 selective_cv_summary.csv count columns; held-group fit/calibration/test |
| S05_task_counts.csv | v28 task_counts.csv |
| S06_rank_records.zlib.b64 | Rank-level sufficient observations from v30 CV and fixed score outputs and v31 fixed outputs, 239 contexts, no chemical identifiers or absolute scores |
| S07_pair_auc.zlib.b64 | All 252 contexts, 5 predictors, two bands; exact twice-concordance numerators and pair counts, fold sums of AP-N |
| S08_fixed_results.csv | v30 five predictors + v31 two diagnostic controls; all-band metrics |
| S09_generic_draws.csv | Exact integer twice-concordance differences from the 32 generic draws per fraction/band |

See [DATA_DICTIONARY.md](DATA_DICTIONARY.md) for encodings, [SOURCE_LOCKS.md](SOURCE_LOCKS.md) for source hashes and missing data, and [REPLAY.md](REPLAY.md) for exact prepared-input replay instructions.

## Methods and frozen implementation

- [v30 code](../../../research/kosha_msds/semiconductor_readacross_v30.py) and [protocol](../../../research/kosha_msds/SEMICONDUCTOR_READACROSS_V30_PROTOCOL_ko.md)
- [v31 code](../../../research/kosha_msds/semiconductor_robustness_v31.py) and [protocol](../../../research/kosha_msds/SEMICONDUCTOR_ROBUSTNESS_V31_PROTOCOL_ko.md)
- [v29 frozen fold construction and baseline](../../../research/kosha_msds/semiconductor_fewshot_v29.py); [17 SMARTS motifs](../../../research/kosha_msds/semiconductor_features_v25.py); [v28 prepared-cohort construction](../../../research/kosha_msds/semiconductor_integrated_v28.py)
- Historical [v28](../../../research/kosha_msds/archive/v28_results_20261203.md), [v29](../../../research/kosha_msds/archive/v29_results_20261203.md), [v30](../../../research/kosha_msds/archive/v30_results_20261203.md), [v31](../../../research/kosha_msds/archive/v31_results_20261203.md) aggregate results.

## Core interpretation

Primary endpoint is blood-system STOT-RE regulatory candidate label, not experimentally established toxic/nontoxic status or human clinical risk. N means nonclassification candidate, not safe. NTP B1 N_study denotes no observed effect under the reviewed test conditions only. Fixed external cohorts were previously inspected; NTP has only four P_obs and one N_study. Repeated folds, generic draws and overlapping negative pairs are dependent; no independent p-values. AUC measures rank discrimination, not accuracy. Adaptive AD membership does not imply accepted prediction or guaranteed precision. Results do not establish causal toxic mechanisms. Report AP-N, abstention and errors as well as AUC. The 252-pair sensitivity keeps the original positive subset fixed, so it is not unconditional sampling robustness.

For a future paper cite the immutable Git commit and separately archive the rights-reviewed complete replay bundle with a persistent repository or DOI. Do not state that the full dataset is freely downloadable until the rights-reviewed Level B archive is actually deposited. The full exact-environment model replay has not yet been performed.
