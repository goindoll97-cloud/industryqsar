# KM-RET v1.9 — 미확인 화학물질까지 이용한 다중과제 자기지도학습

## 하나의 연구 질문
유해성별 비분류 후보가 부족하더라도, 다른 유해성의 확인된 라벨과 미확인 화학물질의 분자구조를 함께 활용하면 건강유해성 예측 및 정보 공백 보완 성능을 개선할 수 있는가?
미확인 정보는 활용할 자원이지 음성 확정 근거가 아니다. 데이터 추가 수집 없음. 기존 v1.7 EU-added PN 데이터와 평가집합을 동결한다. v1.8 target-weighted 결과(사용자 결과 파일에서 보고된 panel AUC .714781 vs baseline .714068, 국내 gap 14/36 vs 14/36)는 개선 근거 부족. v1.9에서는 대상 산업 구조의 가중치 조정 대신 분자 정보 공유와 fit-only self-supervision을 검증한다.

## 데이터의 실제 단위
P/N/U는 endpoint별 기록. N은 비분류 후보이며 무독성 확정 아님. U는 해당 endpoint 분류 미확인. KOSHA 전체 분류정보 부재/수집실패/불명확 category는 v0.7에서 hold. NITE는 기존 동결 후보 라벨 유지. ECHA 미수록은 새 U/N으로 생성하지 않는다.
v1.5 사용자 ZIP cohort.csv 직접 집계: fit 8561 endpoint records, 2181 exact input SMILES, 2151 components. 981 structures with any PN, 780 of these also explicit U, 1200 structures without PN (1171 all four explicit U). 30 additional exact structures within components are not treated as identical labels. v1.7 adds 275 positive records from 225 CAS; final v1.7 structure-level count must be computed by audit because echa_added_fit.csv was not included in prior ZIP. Existing v1.7 counts P1742 N629 U6465. 
Audit creates exact input SMILES x four endpoints matrix, preserving explicit U and absent slots separately. No cross-structure copying of labels. Require disjoint CAS, component, SMILES, identical Morgan fingerprints across fit vs validation/general evaluation/panel. v1.5 original ZIP separately checked: zero such overlaps. Full v1.7 checked locally at audit; fail closed if overlap. No pretraining on validation, general evaluation, or semiconductor targets. This is not v1.8 transductive adaptation.

## Five comparable methods
A_global: frozen v1.7 Morgan-SVM PN; reproduce original evaluation scores.
B_single_mlp: four independent Morgan MLPs on endpoint PN only.
C_masked_multitask: shared encoder with four independent sigmoid outputs, label mask. Any known PN trains only its corresponding head and shared encoder. Unknown label has exactly zero supervised gradient. No requirement that all four labels be present.
D_ssl_labeled: pretrain masked Morgan bit reconstruction on structures with at least one PN; then same C supervised multitask learning.
E_ssl_all: pretrain masked Morgan bit reconstruction on all eligible fit structures including every U-only structure; then same C supervised multitask learning.
Primary E-D measures added U-only structures against matched pretraining budget. E-C overall pretraining contribution, C-B cross-task transfer, E-A practical comparison. Pretraining D and E match sampled structures and optimizer steps per epoch; D repeats labeled structures, E sees each eligible fit structure once. Same supervised cohort, objective, initialization scheme and optimization order for C/D/E. Neural checkpoint epoch selected separately by common validation macro AUC/AP (not per endpoint), hence primary compares validation-selected pipelines, not strictly identical supervised epochs. Report selected epochs and ranking; no target label selection.

## Architecture and objective
Morgan radius2 2048-bit (frozen). 2048->256->128 shared encoder, LayerNorm/GELU/dropout .2, linear classification heads. SSL decoder predicts original hidden fingerprint bits. Random hide 20% of bits with -1 mask sentinel. Reconstruction balances hidden active bits vs hidden zero bits to avoid trivial all-zero prediction. No hazard labels used for pretraining. No pseudo-labels, no nnPU class prior assumption. All U structures contribute structural representation training, not endpoint-specific toxicity labels.
60 SSL epochs for D/E; 80 supervised epochs for B/C/D/E, candidate checkpoints at 20/40/60/80. AdamW lr .001, weight_decay .0001, batch128. Masked BCE class/task-balanced by inverse class frequency calculated on fit. Seeds 42/43/44; neural seeds genuinely differ; SVM deterministic. Per-method checkpoint chosen on macro validation AUC then AP across four endpoints and all three seeds; one overall method selected by same criterion. 12 A + 12 B + 9 C/D/E = 33 selected model files; 84 neural candidate checkpoints plus 12 SVM artifacts stored locally. No extra hyperparameter or endpoint-by-endpoint model search.

## Evaluation
Fixed PN candidate validation/general/panel; same endpoint PN anchor sets for AD to enable comparison. Thresholds from validation only, min_AD=.4, empirical precision=.8, min_support=10. Only P candidate or abstain. AP, ROC-AUC, recall, precision, coverage, AD, budget metrics; domestic gap subset via existing v1.8 strict KOSHA endpoint_not_listed/U + NITE reference. All U records used in E self-supervision; train_U column for C/D/E counts explicit U records whose structures are used indirectly, never U hazard labels. A/B train_U=0. Keep distinction between actual reference U and model abstention. Evaluate primary E-D, secondary E-C/C-B/E-A with 5000 paired component bootstrap draws on mean seed scores (not same estimator as mean seed AUC), macro only if all four tasks have both classes. CI reflects fixed-fit sample variation only; prior panel used repeatedly, exploratory not independent. Reference classes are candidates. Model score sigmoid not calibrated probability; no actual safety or risk claim. Improvement not guaranteed. 
Potential limitations: masked fingerprint recovery might learn bit patterns unrelated to toxicity, task sharing may have negative transfer, E/D checkpoint epochs may differ, labels are incomplete/nonrandom, rare N makes uncertainty large. Consider outcomes including no improvement; don't repeatedly tune historical panel.

## Execution
Existing Windows chemprop env, D:\semiconducterqsar. No new package or download.
```powershell
cd D:\semiconducterqsar
git pull --ff-only
conda activate chemprop
python -m py_compile research/kosha_msds/semiconductor_multitask.py
python research/kosha_msds/semiconductor_multitask.py smoke
python research/kosha_msds/semiconductor_multitask.py audit
python research/kosha_msds/semiconductor_multitask.py train --device cpu
python research/kosha_msds/semiconductor_multitask.py evaluate --device cpu
```
CUDA optional if installed torch supports it, specify --device cuda for both train/evaluate. No package reinstall. Source run defaults semiconductor_echa_v17_fix, relocated workbook via existing v1.8 loader, hashes locked. Partial runs: preserve; choose same new --run name on audit/train/evaluate. No modification of v1.7 or v1.8 scripts. Training logs every 10 epochs, learning_curves.csv includes supervised and SSL loss and updates. 
```powershell
$dir = "outputs/kosha_msds/semiconductor_multitask_v19"
Compress-Archive -Path "$dir/audit_manifest.json","$dir/label_pattern_counts.csv","$dir/endpoint_counts.csv","$dir/learning_curves.csv","$dir/checkpoint_*.csv","$dir/validation_*.csv","$dir/selection.json","$dir/training_manifest.json","$dir/evaluation_*.csv","$dir/evaluation_manifest.json","$dir/domestic_gap_metrics.csv","$dir/budget_metrics.csv","$dir/paired_bootstrap.json" -DestinationPath "semiconductor_multitask_v19.zip" -Force
```
Keep fit_label_matrix.csv/models/raw sources local. The actual training code is committed; local independent small tensor tests verified masked loss zero gradient on unknowns and SSL encoder gradients, but end-to-end script on user's environment and actual v1.9 results are not yet verified. Run smoke first; if errors, share traceback.
