# KM-RET v1.6 — Harada-inspired 분자표현 개선 실험 (2026-12-01)

## 목적과 논문 범위
v1.5의 반도체 산업군 홀드아웃에서 Morgan-SVM PN/PNU25의 반도체 Macro AUC는 각각 0.6781/0.7005로 보고되었으나 차이는 확증되지 않았다. 반도체 P/N 후보의 심한 불균형, 특히 발암성·생식독성·STOT-RE N 부족 및 역사적 평가자료 재사용이 한계이다. 이번은 새로운 알고리즘 무한 탐색이 아니라 SMILES 표현 학습 개선의 효과를 통제 비교하는 마지막 주요 모델개발 실험으로 계획한다. 논문 본문은 데이터 구성(P/N/U), 구조기반 모델 비교, 반도체 적용이라는 세 단계로 압축하고 증강/TTA ablation, 3 seed별 결과, 전체 실험 로그와 이전 버전 비교는 보충자료에 둔다. 결과가 불리해도 누락하지 않는다.

Harada et al. (2025), Direct Prediction of Chemical Hazards in GHS Classification Using SMILES Representation for Health and Safety Applications, DOI 10.1021/acs.chas.5c00035의 SMILES 증강, 전체 encoder fine-tuning, TTA 개념을 응용한다. 동일 사전학습 모델·데이터·구현을 재현한 것이 아니다. GHS category 다중분류는 이번 범위에서 제외한다. 출처 확대, 별도 scaffold 검증, 실무 근거 평가 등은 다음 단계이며 현 코드에는 포함하지 않는다.

## 1. 고정 비교군
- A Morgan-SVM (v1.5 기준 알고리즘)
- B ChemBERTa frozen masked-mean embedding + SVM (v1.3 최적 설정 유지)
- C ChemBERTa 전체 fine-tuning, canonical 학습/예측
- D ChemBERTa 전체 fine-tuning, randomized SMILES 학습/canonical 예측
- E C의 동일 체크포인트, TTA 예측
- F D의 동일 체크포인트, TTA 예측

모두 PN 및 PNU25 각각 시행한다. 6 예측 방식 × 2 학습자료 구성 = 12개 설정. 실제 학습은 4 방식(A/B/C/D) × 2 자료구성 × 4 endpoint × 3 seed = 96 model bundles, 그중 SVM 48 및 neural 48. E/F는 새로 학습하지 않는다. 고정 seed 42,43,44. 모든 endpoint에 같은 알고리즘 및 데이터 구성을 선택하며 endpoint별 우승 모델 조합 금지.

## 2. 공통 평가집합 및 증강 누출 방지
원래 로컬 v1.5 audit, training, evaluation manifest 및 해시, 기존 v1.3 설정과 모든 원천 의존성을 확인. 반도체 전체 249 CAS와 연결 구조 그룹 제외 원칙 및 v1.5 기존 평가/학습 분할 유지. 원래 저장소 코드와 실제 v1.5 audit hash가 다르면 중단한다. v1.5 원본/결과 덮어쓰기 금지. 예측 적격 구조만 사용.

분자당 최대 10개 고유 SMILES(canonical 포함), deterministic atom renumbering, 동일 canonical isomeric SMILES로 역변환 확인. 입체화학·분자 동질성 유지. tokenizer는 immutable ChemBERTa revision. 모델 위치 임베딩 한도와 256 token 중 작은 값을 사용, 임의 truncation 금지. Canonical token sequence가 서로 다른 component에서 동일하거나 token 한도 초과면 해당 component 전체를 공통 cohort에서 제외. Augmented view가 다른 component의 canonical/random token과 충돌하면 해당 random view를 제외. 같은 물질의 동일 token view 중복도 제외. Frozen embedding exact collision은 모든 관련 component를 제외. 평가 label이나 score를 이용한 제거 없음. 평가 구조의 표현 중복 사전 감사는 label-free이며 순수 신규 외부검증은 아니다. 유해성별/분할별 P/N/U 수와 제외 사유 공개. U 및 P/N의 최소 학습 class 수 10, 일반 validation P/N 존재 여부 확인. 부족하면 학습 중단. 공통 cohort가 달라질 수 있으므로 A/B도 재학습하여 동일 표본 비교. v1.5의 이전 점수와 직접 차이를 주장하지 않는다.

## 3. 가중치 및 학습 설정
기존 DeepChem/ChemBERTa-77M-MLM 고정 revision d62f784b9a0a3aab09c788a7fb95a8e1ce89116f (foundation_benchmark.py ENCODERS). RoBERTa backbone 전체 trainable, special token 제외 mean pooling + dropout + linear binary head. 실제 config layers/heads/hidden size는 manifest에 기록. Harada의 architecture를 그대로 복제하지 않는다. AdamW lr 5e-6, weight decay .5, dropout .1, batch16, gradient accumulation8, max30 epoch, patience5, linear warmup/decay 및 gradient clipping1.0. 30 epoch 제한과 patience 및 LR schedule은 계산량을 고려해 본 연구에서 사전 지정한 설정이며 Harada 정확 재현값이 아니다. 일반 validation canonical ROC-AUC, 동률 AP에 따른 endpoint별 best epoch; TTA와 non-TTA는 같은 checkpoint. 모든 설정/seed에서 동일 정책. GPU backend 비결정성 가능.

Neural PN은 전체 sample weight mass P .5/N .5. Neural PNU25는 P .5/N .375/U .125, U는 임시 weak contrast target(확정 음성 아님), 매 epoch 적격 U 모두 활용. 원래 SVM PNU25는 v1.3의 disjoint U bagging 유지. Neural은 한 모델의 weighted BCE이며 SVM bagging과 동일 최적화 방법이 아니다. 따라서 cross-family 비교는 전체 방법 비교이지 U만의 인과효과 증명은 아님. Augmented neural 모델은 매 epoch 물질당 한 view를 순환 선택(최대 10종), canonical 모델도 물질당 한 번, 고유 분자 수 및 loss weight 유지. 최대 10배 정적 학습행 복제는 하지 않으며 이 때문에 Harada와도 다르다. TTA는 적격 distinct token views의 sigmoid score 평균, 표준편차(표현 변동성에 한정) 및 view 수 기록. sigmoid/SVM margin 모두 교정된 독성 발생 확률이 아니다.

## 4. 모델 선정 및 평가
일반 화학물질 validation에서 4 endpoint와 3 seed 동일 가중 평균 Macro ROC-AUC, tie AP 및 고정 lexical tie-break로 한 설정 선정. validation threshold는 기존 AD >=0.4, precision >=0.8, support >=10 경험적 규칙을 적용하되 P/U만 허용. 기준 미충족은 U(보류). 선택은 evaluation 전에 selection.json으로 고정. 일반 개발평가 및 기존 반도체 홀드아웃 12개 방식 결과는 모두 저장하지만 재선정/튜닝하지 않는다. 단일-class endpoint AUC/AP 공란, 모든 4개 metric 가능할 때만 macro. 동일 구성 내 endpoint별 성능과 recall/precision/coverage, AD, AP/top10% precision, 평가 표본수 보고. 최종 선택 설정의 반도체 우선 검토표만 별도 출력. 동일 평가 표본으로 paired comparison, 변동성과 표본수 확인 필요. P/N은 분류 후보; 안전·독성 확정 아님. 과거 사용한 반도체 panel의 성능은 탐색적 비교, 신규 독립 검증 필요. 사전학습 자체에 동일 화학물질이 포함되지 않았다는 보장은 없음.

## 5. 실행 (Windows PowerShell, 기존 v1.5 실행 환경)
기존 로컬 v1.5 및 v1.3 결과 CSV/JSON, 원천 파일과 Python 환경을 그대로 유지. 사용자 v1.5 성공 환경은 chemprop. 기존 transformers >=4.48,<5, PyTorch/CUDA 및 RDKit 사용. probe는 고정 checkpoint 다운로드/캐시 사용, 합성 4개 입력의 실제 gradient step 테스트이며 실제 독성 학습이 아님. 모든 모델 학습/평가는 로컬에서 실행. smoke는 synthetic 구조 및 가중치 감사. 신규 코드는 GitHub 저장 및 정적 검토, 사용자 환경 실제 실행 미확인.
```powershell
cd D:\semiconducterqsar
git switch main
git pull --ff-only
conda activate chemprop
python -m py_compile research/kosha_msds/semiconductor_harada.py
python research/kosha_msds/semiconductor_harada.py smoke
python research/kosha_msds/semiconductor_harada.py probe --device cuda
python research/kosha_msds/semiconductor_harada.py audit --device cuda
```
TRAIN BLOCKED 또는 오류 발생 시 중단, 로그 공유. probe에서 CUDA 오류면 설치를 무작정 바꾸지 말고 오류 먼저 확인. CPU도 명시적으로 가능하지만 fine-tuning 계산량이 크다. audit/train/evaluate 동일 device 사용. 결과 폴더 변경 시 동일 --run semiconductor_harada_v16_retry 등 모든 단계에 지정. 기존 v1.5가 다른 run 명칭이면 audit에 --previous-run 지정.
```powershell
python research/kosha_msds/semiconductor_harada.py train --device cuda
python research/kosha_msds/semiconductor_harada.py evaluate --device cuda
Compress-Archive -Path "outputs/kosha_msds/semiconductor_harada_v16/*.csv","outputs/kosha_msds/semiconductor_harada_v16/*.json" -DestinationPath "semiconductor_harada_v16.zip" -Force
```
train은 job 단위 checkpoint/manifest 검증 후 완료된 job을 건너뛰며 중단된 job은 처음부터 다시 실행. 완전한 training_manifest 생성 후 train 재실행 금지. 새 run 또는 코드 변경 시 audit부터 새로. model.pt, model.joblib, frozen.npz는 로컬 유지; 결과 ZIP은 CSV/JSON만. 결과 확인 후 최종 모델을 신규 독립 자료에서 확증 및 반도체 미확인 물질 근거 검토를 진행. 연구 결과가 없는 상태에서 성능 향상을 보장하지 않는다.
