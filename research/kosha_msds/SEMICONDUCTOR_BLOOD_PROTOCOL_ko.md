# KM-RET v2.0 — 혈액독성 중심 근거 기반 다중과제학습

## 연구 질문
제한된 혈액독성 분류자료를 보완하기 위해 다른 장기독성과 GHS 유해성 및 개별 독성시험 결과를 보조과제로 활용하면 반도체 화학물질의 혈액독성 선별 성능이 개선되는가?
최종 목표 하나: STOT-RE 혈액/조혈계 표적장기 분류 후보 예측. 백혈병, 백혈병 위험도, 모든 혈액학적 변화 또는 안전성 예측이 아님. 기존 v1.7 고정된 CAS/분자구조/component 분할과 반도체 패널 사용; v1.9 전체 SSL 실패 결과 이후 연구 질문 변경. 이미 반복 활용된 역사적 패널로 독립 외부검증이라고 주장하지 않는다. 새 자료 수집 없음.

## 원본 및 예비 조사
사용자가 업로드한 list_all_rationale_e.xlsx 실제 SHA256:
e57ac6c4b6d8f105f913c6a94827888920f3605c3869b2f9370d30235bb68789
원본 all_fy_rationale 시트 189211 data rows, STOT-RE 5595 역사 기록. 기존 v1.5 cohort/panel_audit와 CAS 기준 최신 연도 단일 기록을 예비 대조(물질 ID/분류 이력 일치 및 구조/성분 중복 제거 전): fit 2189 CAS 중 STOT 후보 1431, 혈액 관련 category 170, 전체 Not classified 11; validation 210 중 35/5; general 291 중 34/7; eligible semiconductor 133 중 15/5. 예비 정규식 수치, 학습 확정 건수 아님. 특히 N 부족/평가 신뢰구간 한계.
실제 감사는 최신 CAS 임의 선택 대신 기존 v0.6 nite_evidence_labels.csv의 CAS+substance ID+fiscal year+classification matched 원문을 사용한다. v0.7 manifest의 정확한 SHA, 원문 workbook SHA와 비교. 원본이 다른 경우 자동 교체하지 않고 중지. NITE 원본/원문/사용자 데이터는 GitHub에 업로드하지 않음.

## P/N/U 및 시험 검토
- P: matched NITE STOT-RE Category 1/2의 명시 혈액·조혈계 표적장기. 혈관만 해당하는 경우 혈액 P 아님. 실제 category 및 근거를 보존.
- N 후보: 명시적 전체 STOT-RE Not classified. 이는 GHS 비분류 후보이지 무혈액독성 실증이 아님. 원문 검토로 충분한 혈액특이 비분류 근거를 추가할 수 있으나 단순 다른 장기 P, 시험 미수행, 혈액 언급 부재, 특정 투여경로만 음성, 저용량/단기간 무영향 등은 N 금지. review_blood_N은 혈액에 대한 분류 판단을 지지하는 충분한 시험/용량/기간/경로 근거가 명시된 경우만 N으로 검토. 불명확하면 HOLD/U. P는 분류표 명시 P만 사용.
- U: 위에 해당하지 않는 모든 미확인. 다른 장기독성 P를 혈액 N으로 대체하지 않음.
- 보조과제: 기존 네 GHS endpoint; NITE의 명시적 간/신장/신경/호흡기/심혈관/생식기관/내분비/면역/소화기 장기 분류. 전체 STOT 비분류 후보는 장기 과제의 후보 N으로 사용(개별 시험 음성은 아님).
- 독성시험 후보: Ames, 염색체 이상, 소핵, mammalian gene mutation, 혈액학적 관찰, 동물 종양, 생식능력, 발달독성. 원문 동일 문장 시험명/결과 표현 co-mention 추출은 검토 후보에 불과. 직접 대상물질 시험인지, 시험 유형, 결과 방향, 유해성, 조건 확인. 유사물질, 인용/타물질, 결과가 상충하는 경우 HOLD. Ames N을 혈액/변이원성 GHS N으로 사용하지 않는다. 관찰 변화가 유해영향인지 불명확하면 HOLD.
- review.csv는 evidence_id, review_label(P/N/HOLD/U/blank), review_note. P/N 입력은 근거 설명 필수. evidence_candidates.csv와 ID로 연결. 검토 전 결과/예측점수 없음. 다른 장기 P를 혈액 N이라고 처리하지 말 것. 실험군/검증군 선정 기준 동일; 혈액 N을 늘리기 위해 결과 확인 후 평가라벨을 바꾸지 말 것.
- 분자구조는 frozen v1.7 exact CAS+SMILES identity 및 NITE v0.7 ledger의 정확한 구조 일치가 필요. train/holdout CAS/SMILES/component/fingerprint disjoint. Main은 split/component별 일치 reference 대표 한 개, 충돌 hold. Aux는 fit-only exact SMILES/task, 다른 구조 라벨 복사 없음. 시험 후보는 fit에서만 보조학습에 활용.

## 실험
M0_svm 혈액 P/N 고정 Morgan-SVM C=1 RBF balanced.
M1_blood_mlp 혈액 단일과제 MLP.
M2_organs 혈액+장기별 독성.
M3_ghs_organs 혈액+장기+기존 4 GHS.
M4_assays 위 전부+검토된 개별 시험 결과.
Main P/N cohort 동일, aux masked BCE, 역빈도 class weight, target loss 50% / aux 평균 50%; single MLP target 100%. Morgan 2048, v1.9 Net 256/128, AdamW lr .001, batch128, seeds42/43/44, checkpoints 5/10/20/40 epochs (v1.9 빠른 과적합 반영). 같은 target 예시를 각 epoch 한번 사용, aux 증가에 따른 updates 차이 기록. 최소 fit P/N 각5, validation 각2 (실행 최소 조건일 뿐 신뢰성 확보 기준 아님), 각 auxiliary task P/N 각5 이상만 사용. 각 단계 추가 과제가 없으면 TRAIN BLOCKED. 이전 실험과 혈액독성 label이 다르므로 v1.7 AUC 직접 비교 불가.
Model/epoch selection on blood validation ROC-AUC then AP across seeds; no target panel selection. Primary M4-M3; M2-M1, M3-M2, M4-M0 secondary. All five methods on same target reference. ROC-AUC, AP, precision@top10%, recall, precision, coverage, AD .4; empirical validation precision .8 min10 positive/abstain. If validation support insufficient threshold remains null; no negative prediction. Score all eligible panel incl reference U, metrics only P/N representative. Paired 5000 component bootstrap mean-seed scores, not mean seed AUC. Very few reference N can make wide confidence intervals, no assurance of improvement. MTL is not inherently novel; establish value empirically.
 
## Windows 실행 — 첫 단계만 먼저
```powershell
cd D:\semiconducterqsar
git pull --ff-only
conda activate chemprop
python -m py_compile research/kosha_msds/semiconductor_blood.py
python research/kosha_msds/semiconductor_blood.py smoke
python research/kosha_msds/semiconductor_blood.py audit
$dir = "outputs/kosha_msds/semiconductor_blood_v20"
Compress-Archive -Path "$dir/audit_manifest.json","$dir/blood_coverage_counts.csv","$dir/evidence_counts.csv","$dir/evidence_candidates.csv","$dir/review.csv","$dir/base_labels.csv" -DestinationPath "semiconductor_blood_v20_audit.zip" -Force
```
사용자는 이 감사 ZIP을 제출. 실제 P/N 및 시험 후보 건수 확인 후 검토 CSV를 채우고 freeze. freeze는 review SHA 고정, 재작성 필요 시 새 run. 검토를 하지 않은 행은 사용하지 않는다. 빈 review로 freeze하면 M4 차단 가능하며 이후 수정하려면 새 run 필요하므로 먼저 감사만 실행.
```powershell
python research/kosha_msds/semiconductor_blood.py freeze
python research/kosha_msds/semiconductor_blood.py train --device cpu
python research/kosha_msds/semiconductor_blood.py evaluate --device cpu
$dir = "outputs/kosha_msds/semiconductor_blood_v20"
Compress-Archive -Path "$dir/*manifest.json","$dir/*counts.csv","$dir/selection.json","$dir/learning_curves.csv","$dir/checkpoint_validation.csv","$dir/evaluation_*.csv","$dir/paired_bootstrap.json" -DestinationPath "semiconductor_blood_v20.zip" -Force
```
CUDA optional same train/evaluate device. v1.7/v1.9 scripts untouched. This new script has been code-reviewed, but no end-to-end smoke/audit/train in user's environment yet. Actual source counts and review eligibility must be confirmed before training.
