# v0.38 — 통합 혈액계 유해성 참조집합의 알고리즘 비교

A323과 B101을 그대로 유지한다. Type 1/2/3 분리 학습 없음. 모든 A323을 동일한 구조군 제외 검증에 사용한다. 기존 11가지 점수 방식은 그대로 유지하고 신규 4개 방식을 비교한다. B는 미확인 후보로 학습/전처리에 사용하지 않는다.

| 신규 방법 | 입력 | 설정 |
|---|---|---|
| k-NN | Morgan Tanimoto | 가장 가까운 참조 5개 평균 |
| PCA-OCSVM | 훈련 A의 Morgan PCA | 최대 16차원, 분산 정규화, RBF, nu=0.1 |
| PCA-GMM | 동일 PCA | 대각 공분산, 3개 성분, reg_covar=0.01, 초기화 3회 |
| PCA-Autoencoder | 동일 PCA | 32-8-32 은닉층, Adam, 200회, 음의 재구성 MSE |

PCA는 매 fold의 학습 A에서만 적합하며 seed=42. PCA-OCSVM은 차원 축소 효과와 알고리즘 차이를 분리하기 위한 대조군이다. 새 모델은 Morgan만 사용하고, 기존 HT 및 물성 결합 방식은 대조군으로 보존한다. 신규 알고리즘 선정 후 특성 추가 효과를 별도로 검토한다. Deep SVDD는 이번 비교에 포함하지 않는다. 모든 설정은 탐색용 고정값으로 최적화하지 않는다. AE는 PCA 공간을 복원하므로 분자 자체 복원이 아니다. 수렴 여부는 기록하며 최적 성능이나 독성 확률을 의미하지 않는다.

## 실행
```powershell
.\start_algorithm_model.bat --ht13
```
기본: resubstitution 및 leave-one-group-out, A323/B101. 전체 323개에 대해 15가지 방식의 검증 결과 9,690행 예정. 같은 구조군(Tanimoto >=0.5 단일 연결), 한 검증 A + 동일 B로 순위 비교. Recall@5/10%, EF, 평균 순위, group-macro Recall@10% 제공. resubstitution은 독립 검증이 아니다.

```powershell
.\start_algorithm_model.bat --ht13 --compound-out
.\start_algorithm_model.bat --ht13 --background expanded
```
첫 명령은 compound-out 추가(14,535행 예정), 둘째는 잠정 B1004 별도 탐색. 두 조건을 동시에 변경하여 성능 개선을 주장하지 않는다.

결과: data/supplementary/hematotoxicity_v037/results/<UTC>/algorithm_summary.csv, algorithm_predictions.csv, algorithm_by_stratum.csv, algorithm_fold_audit.csv, algorithm_candidate_ranking.csv, expansion_manifest.json 및 기존 특성·구조군 표.

## 검증 및 한계
기존 A33/B102, HT13 로컬 fixture에서 세 검증방식 및 15개 모델, 1,485행 실행 완료. 기존 11개 기준선 재현, 쿼리 B 변경 시 동일 검증 A 신규 점수 일치 확인. Group-Out Recall@10% 신규 kNN 9.09%, PCA-OCSVM 18.18%, GMM 15.15%, AE 9.09%. GMM 비수렴 0/64 fold; AE 64/64 fold 모두 200회 한도 도달 경고. 최적화된 결과가 아니며 A323 성능으로 해석 금지. A323 전체 신규 모델 실행 및 Windows 배치 자체는 미검증. 출처 중복 독립 감사 미완료, 최종 독성·인체 흡입·질병 예측 라벨 없음. 후보는 음성이 아니므로 정확도/특이도/독성 확률을 산출하지 않는다. 모형은 유형을 분리하지 않으며 분자별 회수율과 구조군별 평균을 함께 평가한다.
