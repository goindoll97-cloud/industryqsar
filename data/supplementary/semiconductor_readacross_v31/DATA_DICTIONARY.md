# Supplementary data dictionary

## Labels and evaluation groups
- P_candidate / N_candidate: positive regulatory classification candidate / nonclassification candidate; not true toxic/nontoxic.
- A_NITE P/N: fixed NITE reference classification; B1_NTP P_obs/N_study: observed effect / no effect within the specified study conditions; different reference endpoints.
- fit 181 = 169 P + 12 N; calibration/validation 45 = 39 P + 6 N; general evaluation 52 = 43 P + 9 N; fixed reference panel 14 (NITE and NTP subsets can overlap; do not add subset sizes as independent data).
- 3357 retained auxiliary labels across 16 tasks; counts include task records, not unique chemicals.
- seed 42,43,44; three intact structural/component groups-based held folds per seed; fractions 25,50,100 refer to fraction of target training examples **within that fold**, not the entire 181.
- AD_lt_0.4: maximum Morgan Tanimoto to current target training set <0.4; AD_ge_0.4 is complementary. Not a universal regulatory applicability domain.
- P and N are counts; pair_weighted_AUC uses weight P*N and gives half credit to ties. AP is average precision treating P as positive; AP_N reverses scores and treats N as positive. Blank means undefined/unavailable, not zero. AP-N means equal-context average for both-class contexts.
- E0: Morgan-SVM; E1: MACCS + 20 RDKit descriptors SVM; R1: Morgan-only local analog; R2: equal mean Morgan/MACCS/physchem; R3: R2 + toxicity-associated motif Jaccard; C_penalty_only/C_shared_only: v31 diagnostic similarity rules. See frozen code for exact definitions.

## S06 rank data
Standard base64 of zlib-compressed UTF-8 JSON. Uncompressed SHA-256: 3c48f5ab09dbfc9992034f981566cafca9966c8bfb5f24ecb047035b83a5a693.
Records:
- [cv30, seed, fold, fraction, method, sequence]
- [fixed30 or fixed31, stage, method, sequence]
Sequences are score-descending. Each digit = (1 if P else 0) + (2 if Morgan_max >= .4 else 0) + (4 if exact score equals preceding score else 0). Ties are preserved before filtering by AD; grouping after filtering must not create artificial ties. Rank order, labels and AD flags suffice for AUC/AP/AP-N; identities, absolute scores, calibration thresholds and raw structures intentionally absent. 135 CV + 20 fixed30 + 84 fixed31 = 239 contexts. Score-rank records are not new labels or synthetic chemistry.

## S07 pair data
Same compression, SHA-256 of decoded JSON 8907be66c1ac539bb849919328914962fdb27733cc433839a3b9e9b90e15e4ab.
contexts: ordered [seed,fold,pair index], 252 records; methods: ordered predictor IDs. bands: all and AD_lt_0.4. pair_weights: P*N per context (identical across methods); twice_concordance: array per method, exact integers equal to twice correctly ordered P-N pairs plus tied pairs. AUC = numerator/(2*weight). AP_N_sum_by_fold: array per method containing AP-N sums over the 28 pairs for each sorted (seed,fold). The mean AP-N is sum/252; individual AP-N per pair is not recoverable from these sums. Not independent observations.

## S09 generic draws
weights: common number of within-fold P-N comparison pairs across all contexts in a fraction/band. Semicolon-separated 32 integers in draw order, equal to twice the concordance-count difference versus R2. Divide by 2*weights to get AUC difference. Generic comparison percentile is descriptive, not a permutation p-value; frequency matching is approximate and does not match all correlations or chemistry.

## S04 selective screening counts
domain_n = passing the corresponding domain criterion; accepted = assigned P/priority for review (otherwise U/abstain). accepted_N = selected nonclassification candidates, not proven nontoxic false positives. Coverage = accepted/n; precision = accepted_P/accepted (undefined when zero); false_discovery_fraction = accepted_N/accepted; lift = precision-P/n; P recall = accepted_P/P; N_selected_fraction = accepted_N/N. AD_lt_0.4_* counts refer to the original Morgan criterion, even under adaptive AD. Values aggregate repeated test records from nine held-group contexts, not 543 unique compounds. Empirical 95% calibration target is not a guaranteed test precision. Public audit checks S04 arithmetic; full calibration and test decision replay requires Level B.

## Exact prepared inputs
primary.csv: original frozen target cohorts including CAS, SMILES, component, split and label; reference.csv: admitted 14-compound panel with study/reference flags; fit_labels.csv: main and eligible auxiliary task records, with provenance fields; aux_exclusion.csv: kept/excluded auxiliary audit; fold_membership.csv: 27 exact train/test context assignments. Column-level provenance of fields not supplied must be checked from the original files, not inferred. Existing source scripts enforce these schemas.
