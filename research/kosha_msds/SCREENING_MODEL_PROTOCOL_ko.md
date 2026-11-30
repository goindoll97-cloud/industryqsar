# KM-RET v0.8 — GHS 유해성 스크리닝 모델

목적: 분자구조로 CMR 및 STOT-RE 항목별 GHS 분류 가능성을 스크리닝하고 기존 국내 MSDS 제2항의 정보 공백 검토를 지원한다. GHS 1/1A/1B/2는 각 endpoint 내 P 후보로 통합하고 원본 국내/NITE 자료의 세부 구분과 근거는 보존한다. 모델 입력은 Morgan fingerprint(2, 2048)이며 MSDS 분류는 학습 정답, 예측 시 입력 특성이 아니다. 실제 독성, 법적 의무, 안전성, 노출위험을 확정하지 않는다. 혈액·조혈계 별도 모델은 검증 음성 부족으로 이번 범위에서 제외.

## 설치 및 실행 (PowerShell, 기존 chemprop 환경)
```powershell
git switch main
git pull --ff-only
python -m pip install xgboost
python -m unittest discover -s research/kosha_msds -p "test_*.py"
python research/kosha_msds/screening_model.py train --label-mode candidate --jobs 2
```
기존 numpy, RDKit, scikit-learn, joblib 필요. XGBoost가 없다면 제외 가능: --algorithms tanimoto,rf,svm,oneclass,pu. API 호출 없음. 기존 qsar_dataset_v07의 두 라벨 ledger 해시를 검증하고 원본 파일은 수정하지 않는다. 새 출력: outputs/kosha_msds/screening_v08. 이미 완성된 run은 덮어쓰지 않는다. 새 실험에는 --run 이름 변경. CPU 기반이며 모델별 진행 로그 출력.

## 모델 및 데이터
A_KOSHA: Tanimoto, One-Class SVM, Bagging PU. 국내 미기재는 U이며 음성 확정하지 않는다.
B_NITE: Tanimoto, RF, SVM, XGBoost, One-Class SVM, Bagging PU (자료 충족 시).
C_combined: 동일 알고리즘. 동일 그룹 P/N 충돌 보류. Bagging PU는 U를 임시 음성 표본으로 반복 샘플링하는 순위 모델, N은 사용하지 않으며 U를 음성 확정하지 않는다. 10개 미만 P/N/U 등 필요한 최소 수량이 부족하면 해당 모델 건너뜀. 고정 파라미터, seed 42. 이 버전은 동일 표본수 통제, 하이퍼파라미터 최적화, Chemprop, 다중과제 모델, 근거 수준 민감도 분석을 수행하지 않는다.

candidate 모드는 명시적 NITE 비분류 후보를 0으로 사용하는 탐색적 GHS 분류 일치 실험. 독성학적으로 확정된 N은 0건임을 유지한다. 기본 모드 reviewed는 review_queue.csv에서 review_status=approved, reviewed_label=P 또는 N, 원래 candidate_label 일치, notes에 근거가 있는 경우에만 승인된 P/N을 사용한다. U는 U로 유지한다. 충분히 수동 검토한 후 별도 run으로 실행한다:
```powershell
python research/kosha_msds/screening_model.py train --label-mode reviewed --run screening_v08_reviewed
```
검토가 없으면 대부분 또는 모든 모델이 건너뛰어지는 것이 정상이다. 이 절차는 검토자 입력을 확인할 뿐 독성학적 판단의 충분성 자체를 검증하지 않는다. 기존 평가 라벨은 여전히 후보이고 독립 출처 검증이 필요하다.

## 구조 분리, 검증, 판정 보류
CAS·연결 SMILES·표준화 group·동일 Morgan fingerprint를 전이적으로 묶고 평가집합과 중복되는 컴포넌트를 모두 격리한다. 동일 특징 그룹의 양성/비분류 충돌 보류. 골격은 실제 SMILES에서 추출, 무고리 구조는 빈 골격으로 전부 묶지 않는다. 훈련 후보의 골격/컴포넌트를 seed 고정 해시로 약 75/25 fit/validation에 배정(실제 비율은 다를 수 있음), 모든 모델 동일 분리 사용. 검증 라벨은 NITE의 P/N 후보 또는 reviewed P/N. A의 가중치 학습은 국내만 사용하지만 판정 문턱 설정은 NITE 검증을 사용함. 이미 확인한 v0.7 평가집합은 개발용이며 완전히 독립적인 최종 테스트가 아니다. 평가와 학습 간 동일 골격은 기본적으로 허용되나 옵션 --purge-eval-scaffolds --run screening_v08_scaffold 로 보수적 민감도 분석 가능. 고유사도 구조는 nearest_train_similarity로 기록하되 완전 격리는 하지 않는다.
검증집합에서 최소 10개 판정 및 관측 precision 0.8 조건을 만족하는 최대 coverage 문턱을 P/N 각각 설정한다. nearest train Morgan similarity 0.4 미만이면 U. 문턱이 없으면 해당 판정을 하지 않는다. PU/OneClass/Tanimoto는 N 판정 금지. 이 기준은 사전 설정한 실험적 초기값이며 독성 확률 또는 통계적 신뢰보장 아님. STOT-RE 검증 비분류 부족으로 N 문턱이 없을 가능성이 높다. 평가 AP, ROC-AUC, 양성 비율, top 10% precision, 전체 양성 recall, P/N precision, coverage 및 판정된 부분집합 MCC를 기록한다. 평가로 문턱을 튜닝하지 않는다.

## 신규 화학물질 스크리닝
입력 CSV에 id, SMILES와 선택적으로 carcinogenicity_msds_status, mutagenicity_msds_status, reproductive_msds_status, stot_re_msds_status를 입력한다. 예:
```csv
id,SMILES,carcinogenicity_msds_status
example,CCO,endpoint_not_listed
```
```powershell
python research/kosha_msds/screening_model.py predict --input new_chemicals.csv --output screening_predictions.csv
```
--model C_combined__carcinogenicity__rf 와 같이 단일 모델 선택 가능. 모델 선택은 개발평가만 보고 확정하지 않는다. 출력은 endpoint별 모델 점수와 유사도, P/N_candidate/U, 기존 국내 분류 상태 및 재검토 후보 표시. P + 국내 미기재/자료 없음/명시적 비분류 입력일 경우 high_review_candidate. 그 외 낮은 신호는 안전하다는 의미가 아니다. 상태를 주지 않으면 기존 분류 확인 필요로 처리. 검증된 최종 법적 우선순위 또는 통합 확률이 아니다. 신원·입체화학·염/혼합물 검토 필요. 다중 조각이나 탄소 없는 입력은 U. joblib은 신뢰하는 로컬 학습 모델만 열어야 하며 외부 모델을 임의로 로드하지 않는다.

## 결과 공유
- benchmark_metrics.csv / benchmark_predictions.csv
- benchmark_summary.json / training_manifest.json
- split_audit.csv / evaluation_audit.csv / skipped_models.csv
- models/ (학습된 joblib; 로컬 보관, 공유 불필요)
먼저 CSV/JSON만 공유한다. 수집 자료와 .env 및 모델 파일은 제외한다. 신규 코드의 전체 모델 학습 실행 및 단위 테스트는 사용자의 환경에서 검증 필요.
