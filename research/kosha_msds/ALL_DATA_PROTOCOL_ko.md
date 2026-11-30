# KM-RET v1.3 — 전체 적격 P/N/U 활용 비교 (2026-11-30)

## v1.2 실제 제출 결과
ZIP optimization_benchmark_v12(1).zip SHA256: 3dd129978db68ee95d0533121e8e9bb3a3d05ff6d3a315f1fe73e5c6697eb4a2.
15개 파일, CRC 정상. 168 trials, 2016 CV endpoint records, 150 모델 manifest, 검증/개발평가 각각 168 metrics 및 21084/22428 predictions. cohort/selection/ranking/training manifest 해시 일치. 예측 점수에서 전체 AUC/AP 재계산 일치(최대 차이 약 1.1e-16). 원본 모델/임베딩은 ZIP에 없어 실제 재학습/토큰 해시 재검증은 하지 못함.

| C_combined | validation AUC | development AUC | development AP |
|---|---:|---:|---:|
| Morgan-SVM | .827622 | .707988 | .654352 |
| Hybrid-SVM | .825069 | .733658 | .663864 |
| ChemBERTa-SVM | .818798 | .732241 | .652238 |
| Hybrid-RF | .805045 | .711252 | .647455 |
| Morgan-RF | .799714 | .681278 | .641141 |
| ChemBERTa-RF | .795319 | .707548 | .645597 |
| MT-GCN | .742509 | .677588 | .670189 |

v1.2 provisional winner C_combined Morgan-SVM: C=1, RBF, gamma=scale, balanced (trial0). Hybrid-SVM also trial0, alpha=.5. Development AUC 최고 Hybrid-SVM이나 개발평가 재선정 금지. v1.2 CV 개선(동일 cohort) C_combined Morgan-SVM/Hybrid-SVM/ChemBERTa-SVM 모두 0; MT-GCN .663659에서 .694607; RF 개선 제한적. 3 seeds SVM 동일 예측으로 독립 분할 검증 아님. Paired component bootstrap 1000 draws, seed42, Hybrid-Morgan AUC difference: validation -.00255, percentile 95% interval [-.02888,.02491] (998 valid); development +.02567, [-.01466,.06706] (1000 valid). 이미 탐색된 데이터의 기술적 불확실성, confirmatory test 아님. Scaffold 내 상관 및 모델 학습 불확실성은 반영하지 않음.

70 source-endpoint rows removed (fit 56, validation 14, 두 source cohort 중복 포함); evaluation 534 endpoint-component rows 유지. 최종 validation 502 rows. audit 기준 CAS/SMILES/component/representation group 교차 split 및 fit CV fold 중복 0, nonempty scaffold 교차 fit CV fold 0, 전체 split 간 scaffold 중복 29. CV 최소 train P/N 74/10, held P/N 17/4. C_combined fit P/N: 318/166,184/345,420/128,622/16. STOT N 심각하게 부족.
Morgan-SVM development: endpoint AUC .688509/.729185/.593652/.820606. macro P recall .4814, coverage .4834. P reference 284 중 P 151, N_candidate 4, U 129. N reference 250 중 P 46, N_candidate 54, U 150. 변이원성 P precision .2667 및 양성 21개 중 4개 N_candidate. 실무 N 판정 안전성 확보 안 됨. 독립 평가에서 문턱 검증 필요.

## v1.3 질문
미확인 U를 추가 활용할 때 P/N supervised 대비 네 항목 전체의 성능과 screening 특성이 개선되는가? 기존 모든 19종을 다시 탐색하지 않고 v1.2의 SVM 3표현과 Morgan-RF를 유지. RF v0.8 bagging PU 10 bags 재현 대조 포함. 최종 하나의 algorithm/source/learning-regime 조합을 4 endpoint 공통으로 비교. MT-GCN 등 제외는 v1.2 기반 탐색 단계 범위 제한이며 최종 우월성 증명이 아님.

- A_KOSHA_PU (국내 P/U)
- B_NITE_PN, C_combined_PN (기존 supervised 기준)
- B_NITE_PU, C_combined_PU (N 후보를 제외하고 P/U)
- B_NITE_PNU25, C_combined_PNU25, B_NITE_PNU50, C_combined_PNU50 (P/N 및 U의 약한 contrast)
- 네 알고리즘 x 9 조합 + 세 PU 조합 legacy PU RF = 39 조합; 3 seeds x 4 endpoints = 468 ensemble/model bundles, 내부 base learners는 U chunk 수에 따라 증가.
- 모든 새 PU/PNU bag은 P를 반복하고 U를 무작위 순서의 disjoint chunks로 분할하여 seed마다 적격 U 전부 한 번씩 포함. PNU는 N도 매 bag 사용. P half mass; negative contrast half mass 중 U fraction .25 또는 .50. PU는 U contrast 100%, N 제외. U는 임시 contrast target으로만 사용하며 원천 라벨 변경 없음. 정식 unbiased/nonnegative PU risk estimator나 class-prior estimator 아님. 가중치 sensitivity는 true positive prevalence 추정치 아님. SCAR/SAR 가정 및 class prior 민감도는 향후 별도 연구 필요. Legacy는 v0.8 방식의 10 random bags (전체 U 사용 보장 안 함). Ensemble 평균은 독성 확률 아님.
- v1.2 C_combined 최적 파라미터를 네 endpoint 및 모든 source/regime에서 고정. 별도 CV 튜닝하지 않아 데이터 활용 차이에 집중. PU/PNU는 명시적 sample weights, SVM/RF 내장 class_weight off. PN baseline은 v1.2 방식. 전체 U fit preprocessing만 허용. PU AD는 P anchors만, PNU/PN은 P/N anchors만; U 자체로 AD를 넓히지 않음. PU N 출력 금지, PNU/PN N은 후보(안전 판정 아님). Thresholds는 기존 .4 AD, .8 precision, 10 support 유지. P_to_N, N_to_P, U usage 보고.
- 원래 v1.1 ChemBERTa cache 보존 및 검증; 추가 적격 fit/validation U 및 evaluation rows 중 미캐시 구조는 같은 immutable HF revision으로 추가 임베딩(기존 벡터 그대로). 전체 raw eligible pool과 평가에서 transitive component/token/exact embedding group 생성. 우선순위 evaluation > validation > fit. 이미 v1.2에서 제거된 labeled fit 자료 복원 금지. Fit endpoint당 representation group 하나, P/N 충돌은 제외, 알려진 P/N 우선. 평가 고정, 검증은 추가 충돌로 일부 감소 가능. PN baseline도 동일 새 cohort에서 다시 측정. 원래 split 및 scaffold 간 누출 한계 지속. 신규 배치/장비의 floating-point embedding 차이 및 근접 임베딩 충돌, 사전학습 중복은 보장하지 않음. 정확한 token hash 추가 점검. 긴 SMILES는 silent truncation 금지(audit 실패 시 공유). held-out U는 학습에 넣지 않음. 전체 원자료 및 미확인 구조 무조건 사용 아님.
- validation 4 endpoint macro AUC, 동률 AP, lexical. 개발평가 train 이후 별도 명령, 순위 유지. 기존 반복 검증 자료라 탐색 결과. 신규 독립 검증 전 recall, false-negative, coverage 목적 기준 사전 확정 및 독립 교정 필요. P/N 후보와 확정독성 분리.

## 실행 (Windows PowerShell)
```powershell
git switch main
git pull --ff-only
conda activate ghsfm
python -m py_compile research/kosha_msds/all_data_benchmark.py
python research/kosha_msds/all_data_benchmark.py smoke
python research/kosha_msds/all_data_benchmark.py audit --device cuda
```
CUDA 불가 시 cpu. smoke는 U coverage/weights 및 12 synthetic fits; audit는 동일 v1.2 cohort 재구축 및 신규 임베딩 추출 포함(학습 없음). HF 접속/원래 revision cache, 원래 v0.7/v0.8/v1.0/v1.1/v1.2 결과 필요. audit 실패 시 로그 공유, 원래 cache 삭제 금지. 아직 실제 사용자 환경에서 신규 코드 실행 검증되지 않음.

```powershell
python research/kosha_msds/all_data_benchmark.py train --device cuda
python research/kosha_msds/all_data_benchmark.py evaluate --device cuda
Compress-Archive -Path "outputs/kosha_msds/all_data_benchmark_v13/*.csv","outputs/kosha_msds/all_data_benchmark_v13/*.json" -DestinationPath "all_data_benchmark_v13.zip" -Force
```
train/evaluate의 SVM/RF는 CPU 사용; CUDA는 embedding extraction용. 모델 수/파일 용량 큼. 새 --run으로 재실행; 자동 resume 없음. 원본 자료/모델/임베딩은 로컬 유지. 사용자에게 ZIP만 요청. cohort_audit/pool_partition_audit/cohort_counts/training_usage, validation metrics/predictions/ranking/selection, train manifest, development metrics/predictions/overall/manifest 확인.
