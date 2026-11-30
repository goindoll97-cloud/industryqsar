# KM-RET v1.1 — Molecular Foundation Model Benchmark

## 목적 및 모델
기존 v1.0의 11가지 알고리즘과 동일한 출처별 P/N 후보 학습·검증·개발평가 집합을 유지한다. MoLFormer 및 ChemBERTa-2의 동결된 사전학습 분자 표현에 RF/SVM/MLP/다중과제 MLP를 적용하여 전체 4개 GHS 항목의 종합 성능을 비교한다. 예측 대상은 GHS 분류 후보이며 확정 독성, 안전성 또는 법적 분류가 아니다. U는 학습 손실에서 제외한다.

- MoLFormer: IBM Research의 공개 **10% ZINC + 10% PubChem** 체크포인트 (전체 11억 분자를 학습한 XL 전체 버전과 구분). 공식 model card의 transformers v4 호환 revision compat-v4, deterministic_eval=True, pooler_output. 원래 사전학습에서 입체정보가 제거되었으므로 이번에는 기존 정확한 SMILES를 그대로 입력하되 입체화학 표현의 한계를 인정한다. https://huggingface.co/ibm-research/MoLFormer-XL-both-10pct
- ChemBERTa-2: DeepChem/ChemBERTa-77M-MLM. 원 제작자 저장소의 safetensors 변환 PR commit d62f784b9a0a3aab09c788a7fb95a8e1ce89116f를 사용(MLM backbone; MTR 아님). 마지막 hidden state에서 padding/special token 제외 평균. https://huggingface.co/DeepChem/ChemBERTa-77M-MLM/tree/d62f784b9a0a3aab09c788a7fb95a8e1ce89116f
- 두 모델의 실제 HF commit SHA, 라이브러리 버전, pooling, 캐시 해시 기록. 공개 체크포인트 다운로드 후 로컬 PyTorch로 계산하며 원격 추론 API는 사용하지 않는다. 사전학습 모델 가중치 fine-tuning은 수행하지 않는다. 사전학습 코퍼스와 평가 구조 중복 가능성은 확인하지 못하므로 완전한 구조 미노출 검증이라고 주장하지 않는다.
- MoLFormer는 모델 제공자의 custom Python code가 필요하다. 모델 카드 및 compat-v4 코드를 검토하고 신뢰하는 경우만 --allow-remote-code 명시. 격리 환경, safetensors 가중치, commit 고정. ChemBERTa는 remote code 불필요. 출처 불명 모델/체크포인트 및 joblib 사용 금지.

## 설치
v0.7, v0.8, v1.0 전체 학습 및 개발평가 출력 폴더 필요(기존 v1.0 모델 파일은 불필요). 기존 환경 보존을 위해 복제 환경 권장. RDKit 버전 2025.09.5 유지.
```powershell
git switch main
git pull --ff-only
conda create -n ghsfm --clone chemprop
conda activate ghsfm
python -m pip install "transformers>=4.48,<5" safetensors huggingface-hub
python -c "import torch,transformers; from rdkit import rdBase; print(torch.__version__,torch.cuda.is_available(),transformers.__version__,rdBase.rdkitVersion)"
python -m unittest discover -s research/kosha_msds -p "test_foundation_benchmark.py"
```
의존성 테스트는 작은 합성 데이터로만 수행. 다음 smoke는 실제 HF 모델 다운로드·추론 검사:
```powershell
python research/kosha_msds/foundation_benchmark.py smoke --device cuda --allow-remote-code
```
CUDA False이면 cpu 사용. 원격 코드 실행을 허용하지 않으려면 --encoders chemberta 로 실행. 라이브러리 및 체크포인트 실제 호환은 아직 검증되지 않음. 오류 발생 시 테스트 로그 보존. 설치 시 기존 RDKit, numpy, torch가 변했는지 확인.

## 실행 순서
```powershell
python research/kosha_msds/foundation_benchmark.py extract --device cuda --allow-remote-code
python research/kosha_msds/foundation_benchmark.py train --device cuda
python research/kosha_msds/foundation_benchmark.py evaluate --device cuda
```
GPU 메모리 부족 시 extract에 --embed-batch 4 추가, 또는 CPU. 캐시 디렉터리 foundation_embeddings_v11의 각 encoder는 완료 manifest가 있으면 해시 확인 후 재사용한다. 불완전 캐시는 별도로 이동 후 재실행. 토큰 길이를 조용히 잘라내지 않으며 길이 제한 초과 시 실패. unknown token 및 동일 토큰/임베딩의 분리 간 충돌을 기록하고 고정 비교를 위해 제외하지 않음. 충돌이 존재하면 독립성 한계를 보고하고 향후 공통 구조분리 민감도 분석 필요. 원래 분자 표현을 해석할 수 없는 물질은 향후 실사용에서 U 처리 검토 필요. 단일 encoder만 실행하려면 smoke/extract/train에 동일하게 --encoders chemberta를 추가하고 별도 --run 이름 사용; evaluate는 manifest를 읽음. 학습 중단 시 부분 결과 보존, 자동 재개 없음.

## 비교 및 선정
- 출처 2개(B_NITE, C_combined), 2개 encoder x 4개 head, 3 seeds 42/43/44, 40 epochs, hidden=128, batch=32. 신규 실제 모델 156개(단일과제 144, 다중과제 12), 신규 endpoint 결과 192개. v1.0의 264개 검증 및 264개 개발평가 기록을 각각 재사용하므로 총 19개 알고리즘 유형, 38개 출처/알고리즘 후보, 456개 endpoint 결과/단계. 기존 모델 재학습하지 않음.
- RF는 v1.0과 동일 설정, SVM은 연속 embedding의 fit-only StandardScaler + RBF C=1. MLP는 fit-only StandardScaler, 기존과 동일 hidden/epoch/dropout/AdamW, 클래스 및 과제 균형 손실, missing mask. MT는 관측 label이 있는 정확한 SMILES만 공유. 분자 표현 변경과 표준화 영향은 함께 반영됨.
- v1.0 cohort audit를 행 단위 검사, baseline predictions로 주요 성능 재계산. 기존 v1.0 선택/manifest 해시 및 입력 스냅샷 확인. 새 모델은 fit만 학습, validation으로 P/N/U 문턱 설정 및 4개 항목 동일 가중치 macro ROC-AUC의 3 seed 평균으로 선정(동률 macro AP). 전체 선택 결과에 기존 v1.0 포함. evaluate는 선택 파일 및 cache/hash 검증 후 별도 개발평가; 순위를 재선정하지 않는다. AD는 v1.0과 동일 task별 Morgan 유사도. 임베딩 기반 AD는 후속 실험.
- 이미 여러 차례 사용한 validation 및 development는 탐색적 개발자료이며 외부 독립 검증이 아니다. 모델 선택의 과적합 가능성 존재. 고정 seed 반복은 분할 반복/신뢰구간이 아니다. STOT-RE 비분류 후보 부족. 최종 확정은 독립 검증, 근거 검토, 판정 기준 개선 후. 이번 범위는 PU 딥러닝, fine-tuning, 하이퍼파라미터 최적화, 신규 물질 예측 CLI, XAI를 포함하지 않는다.

## 결과 전달
```powershell
Compress-Archive -Path "outputs/kosha_msds/foundation_benchmark_v11/*.csv","outputs/kosha_msds/foundation_benchmark_v11/*.json" -DestinationPath "foundation_benchmark_v11.zip" -Force
```
validation_metrics/predictions와 development_metrics/predictions는 신규 모델만 포함, overall_validation_ranking 및 development_overall에는 기존 v1.0도 포함. embedding_quality.csv, representation_collisions.csv, training_loss.csv, training_manifest.json(cache metadata 포함), selection.json, development_manifest.json. 모델 및 임베딩 npz는 로컬 보관. 실제 다운로드 및 전체 학습/테스트는 사용자 환경에서 검증 필요.
