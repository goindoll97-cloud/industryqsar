# v2.9 — Evidence-guided few-shot QSAR, fixed data benchmark (2026-12-03)

## Scope and archived research
v2.8 remains a separate manuscript candidate: archive/v28_results_20261203.md. No old code, data or result files changed. v2.9 tests whether synthetic-prior tabular foundation models and cross-fitted toxicity evidence improve regulatory blood STOT-RE candidate ranking under scarce primary labels and scaffold shift. No new toxicity data, no synthesized labels, no clinical or workplace risk prediction. v2.8's raw data and predictions remain local. Regulatory N means nonclassification candidate, not proven absence of toxicity.

## Frozen source
Use the completed original outputs/kosha_msds/semiconductor_integrated_v28 directory, not only its submitted ZIP. Gate SHA256 523466e86381575df5fec81279cc57e2283f3977f04cb23c44d713122cf0422c and training manifest SHA256 34b9ab2e4f46ddd84a1e1db23c70a0718c904bee30cf3b284b80558778f3a06c. All 6 gate artifact hashes checked, including primary.csv, reference.csv, fit_labels.csv, aux_exclusion.csv and both count tables. 181 primary fit (169P/12N), 45 validation, 52 general, 14 reference. Existing 16 auxiliary tasks (4 GHS, 9 organ, 3 reviewed assays). NIST185/historical249 exclusion inherited from the exact v28 gate; v29 also rechecks CAS, SMILES, component and identical Morgan FP against available fixed holdouts. No U converted to N. No v26 candidate observation labels. Study-level source overlap remains unresolved.

## Prespecified model and representation
TabPFN package 6.2.0, explicit purely synthetic checkpoint tabpfn-v2.5-classifier-v2.5_default-2.ckpt (not default real-data-finetuned weights, not current latest version). 4 estimators, fixed seed, no hyperparameter search. Local model inference only, telemetry opted out by default. Official weights gated; review research/internal evaluation license and accept its terms personally. Not for commercial/production use. No weights committed. Record SHA256 of locally downloaded checkpoint and software versions. Model card: https://huggingface.co/Prior-Labs/tabpfn_2_5 ; package: https://pypi.org/project/tabpfn/6.2.0/ . Related study https://doi.org/10.1021/acs.est.6c05983 and https://doi.org/10.1021/acs.jcim.5c02823 . Not a claim of first TabPFN QSAR.

Five fixed methods:
- E0_Morgan_SVM: v28 raw 2048-bit radius2 Morgan SVM, C=1/RBF/gamma scale/class_weight balanced.
- E1_SVM_base and E1_TabPFN_base: common 167 MACCS columns + 20 RDKit descriptors; training-only finite-column filtering, median imputation, constant removal, standardization. Identical matrix per pair; algorithms use their own native class handling.
- E2_SVM_evidence and E2_TabPFN_evidence: same base representation plus 16 cross-fitted auxiliary Morgan-SVM margins (tanh transformed) and 16 availability flags. Each task requires at least five P and five N in its actual training subset, otherwise margin=0 and availability=0. No invented outcome. Training-only constant columns removed. These are learned proxy scores, not directly observed query assay data or calibrated toxicity probabilities. Morgan SVM remains baseline and auxiliary representation. No mechanism SMARTS or LLM retrieval in this first-stage experiment; those and new uncertainty calibration remain future stages if supported.

## Scarcity and OOD design
Build transitive grouping on frozen fit primary+auxiliary components and nonempty Bemis-Murcko scaffolds; acyclic molecules grouped by component. Fail if identical FP crosses groups. Outer repeated count-balanced grouped 3-fold CV of original fit181, seeds42/43/44. The initial audit found 96 groups, largest 73/181; first-support SGKF created held folds of 5/123/53 (seed42). Before any v29 outcome evaluation, replace split construction by 512 seeded greedy intact-group assignments; minimize sum squared fold-size deviations plus 25 times sum squared N-count deviations, with >=2 of each class per held fold and >=4 of each per training fold. This is a heuristic, not a proof of optimum; no model scores enter allocation. Freeze actual split seed, candidate index and assignments. No eligible split -> block, not silently relax. Preserve original audit. Report equal-fold and within-fold P*N pair-weighted AUC and paired contrasts; do not pool incomparable raw scores across folds. Nested class-stratified target-label samples 25/50/100% within each outer train; at least 2 each in sampled context. Same samples across all models, nested within seed/fold. 10% omitted because minority support too small. Actual sample sizes rather than assumed fractions reported. Total 27 contexts, 135 method fits, 54 TabPFN fits (plus smoke and fixed evaluation). Repeated CV folds are dependent.

All auxiliary tasks remove the entire outer held scaffold/component groups. For E2 training features, GroupKFold(3) within current sampled primary context, remove each inner held group from every auxiliary task before predicting its held training rows. Query features fitted on eligible outer auxiliary data, never query labels. Full auxiliary pool is deliberately held fixed across scarcity fractions within each outer fold; reducing target labels is not reducing total available information. Some target-omitted molecules can remain in auxiliary tasks within permitted groups. OOF models can have less support than query feature models; availability logged, distribution mismatch is a limitation. No target-task scores used as evidence features. No evaluation test labels passed to models or preprocessing.

## Evaluation
Primary contrasts E1 TabPFN vs E1 SVM (algorithm), E2 TabPFN vs E1 TabPFN (evidence), E2 TabPFN vs E2 SVM (algorithm on matched evidence); E2 TabPFN vs E0 secondary. ROC-AUC, positive and negative AP, reference prevalence, counts, paired fold deltas. No significance claim on repeated fold means. Similarity to primary context (not auxiliary pool) for each fraction and query. Report all, <.4, >=.4, plus finer similarity intervals; AUC only with both classes, small bands descriptive. Positive-priority review coverage vs false discovery fraction at fixed fractions with fractional tie handling, not a calibrated uncertainty or operational acceptance policy; no AD threshold relaxation. High prevalence makes precision alone misleading. Genuine reliable AD expansion requires separately validated error control in future stage.
After CV completes, fixed original fit181 -> validation45, general52, reference14; seed42 only, all five methods, no selection by reference. Fixed stage allows shared scaffolds like v28; not equivalent to outer CV. NITE A 5/2, NTP B1 4/1, AI-SHIPS B2 6 positive records (retrieval only), observed-not-formal-P retrieval. Distinct endpoints, no cross-stage AUC significance test. Reproduce v28 E0 raw scores if original predictions available and report difference. All previously seen evaluation cohorts exploratory; no claim of independent prospective external validation. New method improvement not assumed.

## Windows PowerShell
Use existing repository root (D: or F: as actually located). Preserve chemprop; clone to separate environment. Install only in clone. Python >=3.9 (3.10–3.13 recommended according to version compatibility); dependency resolution may change versions in clone, so pip check before proceeding. No need to re-run any prior data collection or model.
```powershell
git switch main
git pull --ff-only
conda create -n qsar_tabpfn --clone chemprop -y
conda activate qsar_tabpfn
python -m pip install "tabpfn==6.2.0"
python -m pip check
python -m py_compile research/kosha_msds/semiconductor_fewshot_v29.py
python research/kosha_msds/semiconductor_fewshot_v29.py audit
```
If audit fails, return traceback. Do not change primary/auxiliary source hashes or split criteria. If environment already exists, activate rather than overwrite. Download the exact checkpoint from https://huggingface.co/Prior-Labs/tabpfn_2_5/blob/main/tabpfn-v2.5-classifier-v2.5_default-2.ckpt after accepting terms. Store in data/private/tabpfn/ with the original filename. Alternatively pass --model-path with its absolute path. Use same checkpoint/device for cv and evaluate; cpu works if compatible, cuda optional only if torch.cuda.is_available(). First run smoke; it makes actual predictions on synthetic toy data with local checkpoint.
```powershell
New-Item -ItemType Directory -Force data/private/tabpfn
# Copy downloaded checkpoint to this directory before smoke.
python research/kosha_msds/semiconductor_fewshot_v29.py smoke --device cpu
$dir = "outputs/kosha_msds/semiconductor_fewshot_v29"
Compress-Archive -Path "$dir/audit_manifest.json","$dir/fold_plan.csv" -DestinationPath "semiconductor_fewshot_v29_audit.zip" -Force
```
After the initial imbalanced audit, use --run semiconductor_fewshot_v29_fix1 consistently for audit/cv/evaluate and set $dir accordingly. Do not overwrite the original run. RDKit version uses rdBase.rdkitVersion. Return new audit ZIP and smoke log first. Full run after both pass:
```powershell
python research/kosha_msds/semiconductor_fewshot_v29.py cv --device cpu
python research/kosha_msds/semiconductor_fewshot_v29.py evaluate --device cpu
$dir = "outputs/kosha_msds/semiconductor_fewshot_v29"
Compress-Archive -Path "$dir/*manifest.json","$dir/fold_plan.csv","$dir/cv_*.csv","$dir/fixed_*.csv" -DestinationPath "semiconductor_fewshot_v29.zip" -Force
```
Keep fold_membership.csv, source tables, and weights local. Predictions contain CAS-level derived labels and are for local research review, not public redistribution. Existing run cannot be overwritten; use same new --run name at all stages for a separate run. Code and APIs reviewed, independent synthetic split and MACCS checks passed, real local checkpoint and full v29 code execution not yet verified. No results yet.

## Audit correction (before CV)
User confirmed real local TabPFN smoke passed and RDKit 2025.09.5. No new data, models, thresholds, package updates or scaffold definition. Largest group stays intact; balanced assignment is not guaranteed to be exactly equal. Existing chemprop environment accepted by user; no additional clone required. Old v29 audit remains frozen and incompatible with the updated code; a fresh --run semiconductor_fewshot_v29_fix1 is mandatory. Actual new folds must be inspected before fitting. All commands for this run use the same --run argument.
