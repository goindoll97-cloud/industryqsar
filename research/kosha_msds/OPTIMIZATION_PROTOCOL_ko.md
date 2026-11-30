# KM-RET v1.2 — Hybrid representation 및 하이퍼파라미터 최적화

## 목적
v1.1까지 19종 비교 완료. 다음에는 RF/SVM(Morgan, ChemBERTa, 복합 표현)과 MT-GCN 7종을 최적화한다. 하나의 알고리즘 및 학습자료 조합을 네 유해성 전체에 사용하며, hyperparameter도 네 항목 공통. v1.0/1.1은 탐색 결과, v1.2는 개발자료 최적화이지 외부 검증이 아니다. P/N 후보는 확정 독성/안전성/법적 분류 아님.

## 데이터 및 누출 관리
v0.7, v0.8, v1.0 전체 결과, v1.1 결과, v1.1 ChemBERTa embedding cache가 필요. 원본 파일 해시, cohort audit, 캐시 무결성을 재확인한다. 기존 embedding을 사용하므로 HF 재다운로드 불필요. v1.1에서 ChemBERTa 교차분할 토큰 충돌 구조 41개(학습16/검증9/평가16), 정확한 임베딩 충돌 구조 6개 보고됨. v1.2에서는 component, exact token hash, exact embedding hash를 전이적으로 묶고 기존 평가 > 검증 > 학습 우선순위로 낮은 분할의 해당 그룹 전체를 제외한다. **모든 후보 동일하게 적용**. 평가집합은 고정. 구조 기반 제거이며 참조 라벨이나 모델 성능으로 제거하지 않는다. 근접 임베딩·사전학습 코퍼스 중복까지 보장하지 않음. 이미 검사한 평가 구조를 이용한 설계이므로 엄격한 독립 평가라고 부르지 않는다. 검증자료도 일부 변경되므로 v1.1 수치를 같은 모집단의 개선으로 직접 비교하지 말 것. CV trial 0을 동일 신규 cohort의 기본 설정 비교로 사용(내부 CV 성능). v1.2의 원본 자료 기반 예비 분할 점검에서 STOT-RE fit N 후보 16개 남았으나 전체 token cache를 사용한 audit에서 최종 확인 필요.

기존 fit 내부에서 component + token/embedding group + nonempty Bemis-Murcko scaffold를 전이적으로 묶어 공통 3-fold로 분리. 모든 항목·출처·알고리즘 동일 fold. 빈 scaffold는 하나로 묶지 않는다. StratifiedGroupKFold 64개 고정 seed 후보 중 fit 라벨 분포 균형만으로 선택. 각 source/task의 각 fold 학습 P/N 각각 >=10, 검증 P/N 각각 >=2 요구. 불가능하면 실패(무작위 분리로 대체하지 않음). 평가/검증과의 scaffold 중복 전체 제거를 의미하지 않는다. 별도 scaffold 완전 격리 외부 평가 필요.

## 모델 및 최적화
- morgan_rf, morgan_svm: 기존 2048-bit Morgan.
- chemberta_rf, chemberta_svm: 기존 384-d frozen embedding.
- hybrid_rf, hybrid_svm: 2432-d 결합. RF는 원자료 연결(트리 분할은 단조 스케일링에 불변), max_features 최적화. SVM은 fit-only ChemBERTa 표준화, Morgan의 중심화된 총분산 제곱근으로 스케일 조정, ChemBERTa의 sqrt(dim)으로 스케일 조정, alpha로 블록 간 상대 가중치 부여. 정규화 통계는 fold train 또는 최종 fit에만 적합.
- mt_gcn: 공통 4출력, Masked BCE, class/task balance; missing U를 N으로 사용하지 않음.
- Optuna TPE seed42, 기본 12 trial/후보, trial0은 기본 hyperparameters. 각 trial의 3 folds × 4 endpoint ROC-AUC 동일 가중치 평균 최대화, 동률 AP 후 trial 번호. RF: trees, depth, leaf, features, class weight. SVM: C, kernel, gamma(RBF만), class weight, hybrid alpha. MT-GCN: layers, hidden, dropout, LR, weight decay, epochs.
- CV 학습 seed42, 최적값 선정 뒤 기존 fit(충돌 제외)에서 seed42/43/44 재학습. 기존 내부 validation에서 threshold 및 전체 모델 순위(4 endpoint macro AUC의 3 seed 평균, 동률 macro AP). 기존 development evaluation은 별도 명령으로 평가, 순위 재선정 금지.
- 기본: 2 출처 × 7 후보 × 12 trial = 168 trials, 2016 fold-endpoint 평가, 1800 실제 CV 모델 fit(ML 1728 + MT 72), 최종 재학습 150 모델(ML 144 + MT 6), 검증 및 개발평가 각각 168 endpoint 기록. 전체 3-fold를 반복 분할하지 않으며 CV trial 결과는 최적화용이지 unbiased nested-CV 성능이 아니다. SVM은 seed가 달라도 결정론적일 수 있음. 기존과 동일 Morgan AD와 validation precision 기반 P/N/U 규칙 유지. AP, top 10% precision, recall, coverage 보고. 선정 기준은 탐색적 기존 규칙이며 최종 실무 목표에 맞춰 별도 신규 자료에서 사전 지정 검증 필요.

## 실행 (Windows PowerShell)
기존 v1.1 실행 환경 ghsfm 사용 권장. RDKit 2025.9.5 유지. v1.1에서 사용한 원래 cache 필수.
```powershell
git switch main
git pull --ff-only
conda activate ghsfm
python -m pip install "optuna>=4,<5"
python -m unittest discover -s research/kosha_msds -p "test_optimization_benchmark.py"
python research/kosha_msds/optimization_benchmark.py audit
python -c "import torch; print(torch.cuda.is_available())"
```
테스트 3개 모두 OK, PyG skip 없어야 함. audit는 실제 cache로 공통 cohort와 fold 가능 여부를 확인하고 학습하지 않음. 오류 발생 시 로그를 공유. CPU/GPU 선택.
```powershell
python research/kosha_msds/optimization_benchmark.py train --device cuda
python research/kosha_msds/optimization_benchmark.py evaluate --device cuda
```
CUDA False이면 cpu. 초기 전체 파이프라인 검증만 원하면 --trials 1 --run optimization_smoke_v12 추가, evaluate에도 동일 --run. 기본 trial만 수행한 smoke는 최적화 결과 아님. 중단 시 부분 CSV와 모델 보존. 자동 resume 없음, 새 --run 사용. 평가에는 자체 생성한 신뢰 가능한 로컬 joblib만 사용.

## 결과
```powershell
Compress-Archive -Path "outputs/kosha_msds/optimization_benchmark_v12/*.csv","outputs/kosha_msds/optimization_benchmark_v12/*.json" -DestinationPath "optimization_benchmark_v12.zip" -Force
```
cohort_audit.csv / cohort_counts.csv / cv_metrics.csv / optuna_trials.csv / best_hyperparameters.csv / validation_metrics.csv / validation_predictions.csv / overall_validation_ranking.csv / selection.json / training_loss.csv / training_manifest.json / development_metrics.csv / development_predictions.csv / development_overall.csv / development_manifest.json. 모델 및 원본 임베딩은 로컬 유지.

## 범위 및 남은 사항
이번은 P/N supervised 최적화. U 전체 사용(PU/PNU), 신규 임베딩 추출, 독립 외부 검증, 근거 수동심사, 최종 전체 적격 개발자료 재학습, 신규 물질 추론 및 XAI는 후속. 실행된 전체 cache 및 실제 모델 학습은 사용자 환경에서 검증 필요. 상세 프로젝트 인수인계: RESEARCH_HANDOFF_ko.md.
