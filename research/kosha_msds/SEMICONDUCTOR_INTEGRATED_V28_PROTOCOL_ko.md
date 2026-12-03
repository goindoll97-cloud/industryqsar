# v2.8 최종 통합 비교 — 혈액 STOT-RE 규제 예측과 시험 관찰의 관계

## 범위
신규 데이터 수집, 신규 알고리즘, 기존 결과 덮어쓰기 없음. v2.0 동결 보조과제와 v2.4 fix1 고정 primary/reference를 연결. v1.7~v1.9 네 GHS 항목 및 PU/PNU/SSL 결과는 별도 기존 실험으로 보존. 미확인 U는 음성이 아니며 v2.8에서 U-only SSL 재실행 없음. 주과제는 혈액/조혈계 STOT-RE 분류 후보 예측이며 백혈병, 임상 영향, 실제 작업장 위험 또는 무독성 판정이 아님.

## 고정 집단과 사전 감사
v24 fix1의 원래 파일 3개 SHA256 고정; v21 audit와 v20 freeze/review 및 원천 코드/환경 해시 검사. 주과제 fit 169P/12N, validation 39P/6N, general 43P/9N. NIST 185종 전체 및 역사적 249종 전부의 CAS와 가능한 모든 구조 앵커를 v21과 동일하게 재구성(경쟁 구조 포함; 네트워크 요청 없음). 원래 독립 평가 ledger 및 v20 비학습 파티션을 제외. v21 저장 component와 재현 component 일치 필수. 보조과제까지 CAS/SMILES/component/fingerprint 차단. 구조 미확보 물질은 CAS만 또는 부분 구조 키로 차단 가능하므로 완전한 identity 및 시험 단위 독립성 보장 아님.
기존 v20의 적격 장기/GHS/검토된 Ames, 염색체 이상, 소핵 보조과제만 사용. v26의 33 P_obs/4 N_study 후보는 사용하지 않음. 제외 후 각 클래스 5건 미만인 과제는 사전에 양쪽 모델에서 제거; 적격 장기, GHS, 검토 시험 과제가 각각 최소 1개 없으면 중단. 기존 v20에서 세 시험이 실제 사용되었으나 v28에서 유지되는 수는 gate 전까지 미확정. 원본 NITE/CEBS/AI-SHIPS 재수집 또는 원문 재배포 없음. 물질 제외 감사가 시험 ID 및 문헌 read-across 공유를 완전히 검증하는 것은 아님.

## 네 모델
- A_svm: v24 Morgan2048 SVC C=1 RBF gamma=scale balanced, 혈액 P/N만.
- B_single: v20 MLP 동일 256/128 encoder, 혈액 P/N만.
- C_regulatory: B에 기존 적격 장기별/GHS 보조과제.
- D_assays: C에 기존 검토된 시험 결과 보조과제.
B/C/D는 seed42/43/44, batch128, AdamW .001, checkpoint 5/10/20/40. 모든 신경망의 epoch당 optimizer update 수 및 target draw 수를 동일하게 설정. D의 최대 적격 과제 크기에 맞춰 전체 과제별 독립 순열 반복표집; 모든 과제 적격 구조가 매 epoch 최소 1회 사용되고 작은 과제 반복. 단일과제 target 100%, 다중과제 target 50% + auxiliary 평균 50%, 과제별 역빈도 BCE. v20의 전체 구조 혼합 batch와 달리 matched task batches이므로 v20 수치와 직접 등치하지 않음. 공통 과제의 seed별 샘플 순서는 일치, dropout 등 학습 경로까지 동일하지 않음. validation 평균 seed ROC-AUC, AP, 빠른 checkpoint 순으로 선택. 모델 간 비교도 validation만 사용. 평가 집단의 점수를 모델 선택에 사용하지 않음. primary contrast D-C. 동일 checkpoint에서 update 수 일치하나 선택된 epoch는 모델마다 다를 수 있음.

## 평가
- validation 및 general: 동일 혈액 분류 P/N 참조.
- A_NITE: 공식 혈액 분류 5P/2N(전체 STOT-RE 비분류 후보).
- B1_NTP: 관찰 4P_obs/시험조건 내 무영향 1N_study. 규제 N으로 변환 금지.
- B2_AI_SHIPS: LOEL 양성 기록 6종, 확인된 N 없음. 14종 reference-only pool에서 recall@2/3/7 및 무작위 기대치. LOEL 자체를 임상독성으로 해석하지 않음.
- seed별 및 평균 seed AUC/AP와 ensemble AUC/AP 별도, 비교쌍 및 동률 재산출, D-C within-stage 기술통계. 서로 다른 A와 B1의 AUC 차이를 직접 통계검정하지 않음. B1 음성 1종, 출처 간 근거 중복, 과거 반복 평가된 panel이므로 탐색적 분석. 14종만 평가하며 185종 전체 선별 결과 아님.
- primary fit 동일 Morgan AD >=.4, validation empirical precision >=.8, 최소 10건 유지. P 후보 또는 U만 출력. 점수는 보정된 독성확률 아님. AD 외 물질 포함 순위 지표를 탐색적으로 제시하되 별도 AD 및 coverage 보고. 임계값 미충족이면 U 유지. 성능 개선을 사전 가정하지 않음.

## Windows PowerShell 실행
기존 chemprop 환경 및 모든 outputs/kosha_msds/v20, v21, v24 fix1 성공 run과 원래 원천/캐시 필요. D: 또는 F: 중 실제 기존 작업 폴더에서 실행. 새 설치/다운로드 불필요.
```powershell
git switch main
git pull --ff-only
conda activate chemprop
python -m py_compile research/kosha_msds/semiconductor_integrated_v28.py
python research/kosha_msds/semiconductor_integrated_v28.py smoke
python research/kosha_msds/semiconductor_integrated_v28.py gate
```
gate가 통과하면 task_counts.csv에서 실제 학습 과제를 확인. 실패하면 오류와 감사 요약 공유; threshold 및 기존 참조 파일 수정 금지. 처음에는 이 단계까지만 실행하여 아래 요약 ZIP 제출.
```powershell
$dir = "outputs/kosha_msds/semiconductor_integrated_v28"
Compress-Archive -Path "$dir/gate_manifest.json","$dir/task_counts.csv","$dir/aux_exclusion_counts.csv" -DestinationPath "semiconductor_integrated_v28_gate.zip" -Force
```
gate 통과 후:
```powershell
python research/kosha_msds/semiconductor_integrated_v28.py train --device cpu
python research/kosha_msds/semiconductor_integrated_v28.py evaluate --device cpu
$dir = "outputs/kosha_msds/semiconductor_integrated_v28"
Compress-Archive -Path "$dir/*manifest.json","$dir/task_counts.csv","$dir/aux_exclusion_counts.csv","$dir/selection.json","$dir/learning_curves.csv","$dir/checkpoint_validation.csv","$dir/evaluation_*.csv","$dir/retrieval_metrics.csv","$dir/D_vs_C.csv" -DestinationPath "semiconductor_integrated_v28.zip" -Force
```
GPU 사용 시 train/evaluate 모두 --device cuda. 기존 모델/fit_labels/aux_exclusion 원문 및 원천 데이터는 로컬 유지. 기존 v24 위치가 다르면 --v24-run에 정확한 기존 run 이름 지정. 실패한 run을 덮어쓰지 말고 새 --run 이름으로 동일 단계 사용. 본 코드 작성 시 기존 GitHub 소스와 API를 대조했으나 사용자 로컬 입력과 환경에서 py_compile/smoke/gate/train/evaluate 실제 실행은 아직 미검증. 최종 수치 없음.
