# KM-RET v1.0 — 전체 유해성 기준 최적 알고리즘 및 다중과제 비교

## 연구 질문 및 사전 지정 선정 기준
GHS CMR/STOT-RE 4개 항목 모두에 동일 알고리즘을 사용하며, 항목별 승자를 조합하지 않는다. 일본 NITE(B) 및 국내외 통합(C)을 별도 후보로 두어 알고리즘과 학습자료 조합 하나를 선택한다. Single-task가 선정되면 동일 알고리즘의 4개 독립 모델, Multi-task가 선정되면 공유 신경망과 4개 출력으로 구성한다. 예측 목표는 P/N 후보. U는 지도학습에서 제외하거나 다중과제 loss에서 mask=0. P/N 후보는 독성학적으로 확정된 양성/음성 또는 법적 분류가 아니다.

선정은 이전 v0.8의 고정 내부 validation에서 4개 항목의 동일 비중 macro ROC-AUC를 계산하고 seed별 macro 평균으로 순위 결정. 동률은 macro AP, 이어 source/algorithm 문자열 순서. 네 항목 및 모든 지정 seed에 대한 유효한 AP/AUC가 없으면 후보 순위에서 제외. AP, top 10% precision, P recall, coverage 및 seed 표준편차도 함께 제시. 이 선정 기준은 실험적이고 AP/recall 등 스크리닝 성능과 상충할 수 있음. 검증집합의 STOT-RE N 후보는 기존 자료 기준 7개뿐이므로 결과 불확실성이 크다. validation은 선정에 사용하는 개발집합이며 기존 v0.9 평가집합도 이미 노출됨. 둘 다 독립 최종 검증이 아니다.

## 알고리즘 및 비교 조건
RF/SVM/XGBoost, single-task MLP/GCN/GINE/AttentiveFP, multi-task MLP/GCN/GINE/AttentiveFP 총 11개 유형. Chemprop 및 사전학습 모델, PU 딥러닝은 이번 범위 아님. ML도 동일 seed마다 재학습하며 v0.9 수치를 그대로 섞지 않는다. RF/SVM/XGB는 v0.8 설정, DL은 AdamW, 40 epochs, hidden 128, batch 32, dropout 0.2. seed 42,43,44. ML과 DL의 최적화 방식은 다르며 튜닝은 미수행. SVM 등 결정론적 모델은 seed 간 동일할 수 있다. 두 출처 × 11유형 × 3 seed = 66개의 완전 후보-반복 조합(22개 source/algorithm 후보), 192개 실제 모델 학습(168 single-task +24 multi-task), 264개 endpoint 성능 행. GPU 실행 시 완전한 결정론을 보장하지 않는다.

동일 v0.7/v0.8의 manifest 및 분리 audit를 graph_benchmark.freeze로 확인한다. 각 endpoint의 대표 P/N 구조를 single과 multi에서 동일하게 유지한다. Multi는 정확한 SMILES의 합집합에 관측 라벨만 기록하고 다른 이성질체나 동일 fingerprint의 다른 SMILES로 라벨을 전파하지 않는다. 학습 구조 그룹은 모든 항목 공통으로 분리되며, 검증/평가 구조는 학습에서 제외된다. Multi에서는 다른 항목의 추가 구조/라벨을 의도적으로 활용하므로 single과 총 입력 구조 수와 최적화 step 수는 다르다. 클래스 및 task별 총 손실 가중치를 균형화한다. MLP는 Morgan, GCN은 원자 연결, GINE과 AttentiveFP는 결합 특성 포함. AttentiveFP는 공유 임베딩 후 출력 head를 붙여 single/multi의 구조를 맞췄기 때문에 v0.9와 head가 다르다.

## 실행
기존 chemprop 환경에서 torch/PyG/RDKit/XGBoost가 작동하고 v0.7/v0.8 폴더가 있어야 한다. Chemprop 패키지 및 CLI는 호출하지 않는다.
```powershell
git switch main
git pull --ff-only
python -m unittest discover -s research/kosha_msds -p "test_overall_benchmark.py"
python -c "import torch; print(torch.cuda.is_available())"
```
4개 테스트가 통과하고 graph test가 skip되지 않아야 한다. 실제 전체 학습 전 작은 테스트 run 가능:
```powershell
python research/kosha_msds/overall_benchmark.py train --algorithms mlp,gine,mt_gine --seeds 42 --epochs 1 --hidden 16 --run overall_smoke_v10 --device cpu
```
smoke 성능을 연구 결과로 쓰지 않는다.
본 학습:
```powershell
python research/kosha_msds/overall_benchmark.py train --device cuda
```
CUDA가 없으면 --device cpu. 단일 seed 예비 비교는 --seeds 42 --run overall_pilot_v10으로 별도 저장. 기본 3 seed로 반복하며 기존 run 덮어쓰지 않음. 중단 시 partial 파일 보존, 자동 재개 미구현; 새 run 사용.

train은 검증 성능만 계산하고 selection.json을 잠근다. 기존 개발용 평가집합 점수는 train에서 계산하지 않는다. 다음 명령으로 이전 평가집합에서 모든 후보를 비교하되 validation 순위를 그대로 유지한다.
```powershell
python research/kosha_msds/overall_benchmark.py evaluate --device cuda
```
선정 후보만 평가하려면 --winner-only 옵션. CPU이면 두 명령 모두 cpu로 변경. --run을 변경했다면 evaluate에도 같은 이름을 입력. 같은 P/N/U 문턱 규칙(v0.8)과 endpoint별 학습 구조에 대한 Morgan 유사도 적용. Multi는 다른 task에서도 구조를 학습하지만 비교 가능한 task별 AD로 제한함. validation threshold는 같은 validation에서 설정하므로 validation 판정 precision/recall은 독립 평가 성능이 아니다. 평가 결과로 모델/seed/문턱을 재선정하지 않는다. seed 변동은 독립 표본 신뢰구간이 아니다. 최종 모델은 별도 독립 출처 평가와 수동 독성 근거 검토 이후 확정. 별도 신규 물질 추론, 파운데이션 모델, XAI, 튜닝 및 반복 구조분할은 후속.

## 결과 공유
outputs/kosha_msds/overall_benchmark_v10 에 validation_metrics.csv, validation_predictions.csv, overall_validation_ranking.csv, selection.json, training_manifest.json, cohort_audit.csv, training_loss.csv, selection_exclusions.csv, development_metrics.csv, development_predictions.csv, development_overall.csv, development_manifest.json 생성. winner-only에서는 development 대신 winner prefix. models/는 로컬 보관, 신뢰하는 자체 모델만 joblib로 열기.
```powershell
Compress-Archive -Path "outputs/kosha_msds/overall_benchmark_v10/*.csv","outputs/kosha_msds/overall_benchmark_v10/*.json" -DestinationPath "overall_benchmark_v10.zip" -Force
```
전체 신규 실행 및 로컬 dependency smoke test는 실행 환경에서 확인 필요.
