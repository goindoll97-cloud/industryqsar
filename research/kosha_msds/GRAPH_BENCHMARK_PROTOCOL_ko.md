# KM-RET v0.9 — ML vs DL 단일과제 비교

목표는 기존 RF/SVM/XGBoost와 MLP, GCN, AttentiveFP, Chemprop v2 D-MPNN의 GHS 대분류 스크리닝 성능을 동일 데이터로 비교하는 것이다. P는 구분 1/1A/1B/2를 통합한 후보, N은 NITE의 명시적 비분류 후보로 확정 음성이 아니다. U는 이번 지도학습에서 제외한다. 국내 단독 P/U 및 One-Class 모델은 v0.8 참고군으로 유지하되 지도학습 성능과 직접 공정 비교하지 않는다. 일본 B_NITE 및 통합 C_combined, CMR 및 STOT-RE 각각 4항목. 다중과제 및 사전학습 모델은 이번 단계에서 제외한다.

## 실행 환경
기존 v0.7/0.8 입력 및 결과 폴더가 저장소에 있어야 한다. v0.8의 RDKit 버전과 동일해야 한다(업로드된 v0.8의 rdBase.rdkitVersion=2025.09.5). 기존 환경을 보존하려면 새 환경을 복제한다. PyTorch/CUDA가 동작하는지 확인하고, 아래 pip 명령으로 Chemprop v2 및 PyG를 설치한다. 설치 후 RDKit 버전과 PyTorch CUDA 사용 여부를 재확인한다. CUDA가 없으면 CPU 사용 가능. PyG의 GCNConv/AttentiveFP는 일반 PyTorch/PyG 설치로 실행 가능하나 로컬 패키지 호환 확인이 필요하다.
```powershell
git switch main
git pull --ff-only
conda create -n ghsdl --clone chemprop
conda activate ghsdl
python -m pip install "chemprop>=2.2,<3" "torch-geometric>=2.6,<3" "rdkit==2025.9.5"
python -c "import torch,chemprop,torch_geometric; from rdkit import rdBase; print(torch.__version__,torch.cuda.is_available(),rdBase.rdkitVersion)"
python -m unittest discover -s research/kosha_msds -p "test_graph_benchmark.py"
```
기존 환경에서 이미 의존성이 충족되면 복제/설치는 생략할 수 있다. Chemprop v1과는 API가 호환되지 않는다. 로컬 테스트가 실패하면 본 학습을 시작하지 않는다.

## 1차 실행
```powershell
python research/kosha_msds/graph_benchmark.py --device cpu
```
CUDA True이면 --device cuda로 변경. 기본 40 epochs, hidden=128, batch_size=32, seed=42, 32개 신규 DL 학습 + 기존 24개 ML 결과(모든 모델 적격 시). ML은 재학습하지 않고 v0.8 기록을 재사용하며 평가 행과 라벨, 수량 및 주요 성능값을 재검증한다. v0.7 해시 및 검토표, v0.8 전체 split/evaluation audit를 재생성하여 행 단위 일치 확인. 같은 대표 구조·학습/검증/평가 컴포넌트를 재구성하고, 같은 유사도 기준 및 검증 문턱을 적용한다. MLP는 Morgan, GCN은 원자 및 연결관계, AttentiveFP는 원자/결합 특성, Chemprop은 공식 원자/결합 featurizer 및 BondMessagePassing. 모든 DL은 class-balanced sample weights, 고정 epoch, 별도 평가로 학습 조건을 조정하지 않는다. Chemprop의 공식 스케줄러와 다른 DL의 AdamW는 차이가 있으므로 완전히 같은 최적화 방식은 아니다. 이 비교는 알고리즘/분자표현을 함께 바꾼 탐색 실험이다.

## 소규모 점검 및 반복 실험 (선택)
```powershell
python research/kosha_msds/graph_benchmark.py --device cpu --endpoints mutagenicity --epochs 5 --run graph_smoke_v09
python research/kosha_msds/graph_benchmark.py --device cuda --seeds 42,43,44 --run graph_repeat_v09
```
첫 명령은 동작 확인용이며 성능 비교 결과로 활용하지 않는다. 반복은 학습 seed에 따른 평균/표준편차이며 데이터 분할의 불확실성이나 신뢰구간은 아님. ML은 기존 단일 seed 결과임. 새로운 run은 기존 결과를 덮어쓰지 않는다. 중단 시 부분 결과 보존, 자동 재개는 미구현이며 별도 --run으로 재실행한다. 1차 결과로 하이퍼파라미터나 모델을 최종 확정하지 않는다. 최종 독립 출처 평가가 필요하다.

## 출력 및 공유
outputs/kosha_msds/graph_benchmark_v09/:
comparison_metrics.csv, comparison_predictions.csv, comparison_summary.csv, paired_cohort.csv, skipped_models.csv, comparison_manifest.json. models/는 로컬 checkpoint 보관, 업로드 불필요. 파일이 모두 만들어지고 manifest가 생성된 뒤 CSV/JSON만 압축한다.
```powershell
Compress-Archive -Path "outputs/kosha_msds/graph_benchmark_v09/*.csv","outputs/kosha_msds/graph_benchmark_v09/*.json" -DestinationPath "graph_benchmark_v09.zip" -Force
```
P/N/U는 검증 precision 기반 실험적 판정이지 확정 안전성/독성/법적 분류가 아니다. STOT-RE의 매우 작은 N 표본 및 높은 양성 비율로 AP 해석 주의. 최종 평가가 이미 노출되었고 일본 라벨로 평가하므로 독립 외부 검증으로 표현하지 않는다. 이번 버전은 신규 물질 추론 CLI, 멀티태스크, PU 딥러닝, 튜닝, paired bootstrap CI 및 scaffold 완전 격리 실험을 포함하지 않는다. 학습 전체 실행과 라이브러리 호환은 실제 환경에서 확인 필요.
