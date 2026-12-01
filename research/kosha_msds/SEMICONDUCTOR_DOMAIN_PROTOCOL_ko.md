# KM-RET v1.8 — 반도체 화학적 공간을 고려한 학습 실험

## 핵심 질문
일반 화학물질 전체를 같은 중요도로 학습하는 것보다, 대상 산업의 분자구조와 관련된 학습자료를 더 중요하게 활용하면 반도체 화학물질의 건강유해성 예측 및 정보 공백 재탐지 성능이 개선되는가?
하나의 핵심 메시지에 집중한다. P/N/U는 데이터 구성 방식, 산업군 홀드아웃은 검증 방법이다. 모델 개발을 위한 알고리즘 추가 탐색과 추가 자료 수집은 종료. 이번 결과가 충분하지 않으면 개선 주장을 하지 않고 적용 한계를 보고하거나 연구 방향 재검토.

## 동결 입력
v1.7 semiconductor_echa_v17_fix의 EU 추가 PN 선정 결과 및 원본 fit/validation/general_evaluation/반도체 참조자료. Morgan 2048 bit radius 2, RBF SVC C=1, gamma=scale, class_weight=balanced. PN만 사용(기존 명시적 비분류 후보 N은 확인된 무독성 아님). 호주 자료, 새 데이터, 신규 알고리즘, PNU25 추가 튜닝 없음.
사용자 제공 v1.7 결과 ZIP에서 확인한 baseline: 내부 검증 macro AUC .835457, 일반 개발평가 .723527, 반도체 .714068, AP .868263, macro recall .404788. 133개 구조 적격 CAS의 구조만 target profile에 사용하되 동일 component 하나로 대표. v1.7 반도체 평가자료 187 endpoint 기록 중 국내 endpoint_not_listed/U 및 해외 참조 후보 조건에 해당하는 57개 group-endpoint 기록 추정(발암성 P3 N2, 변이원성 P3 N15, 생식독성 P13 N3, STOT-RE P17 N1). 정확한 NITE 출처까지 로컬에서 검증하여 확정. 특히 N=1인 endpoint의 성능 불확실성이 큼. 국내 미수록은 실제 독성 없음이나 전체 SDS 정보 공백과 동일하지 않음.

## 사전 고정된 비교
A_global: EU 추가 기존 PN 전체 학습.
B_target_subset: P, N 각각 반도체 대상 구조에 유사한 상위 50%만 학습. 최소 각 10건, 원래 학습수가 10 미만이면 중단. 클래스별 표본을 유지.
C_target_weighted: 기존 PN 전체 학습. 각 endpoint의 P, N 클래스 내부 유사도 중간순위 percentile r=(midrank-0.5)/n, weight=0.5+r, 클래스별 평균 1로 정규화. 기존 class_weight=balanced 유지; 총 클래스 가중 질량 변동 없음.
D_random_subset: B와 동일한 클래스별 표본 크기의 무작위 부분집합, 표본 크기 감소 효과 통제 목적의 보조 대조군.
유사도는 기존 학습 분자의 Morgan fingerprint와 target profile 고유 component 각각의 Tanimoto similarity 중 상위 5개 평균. 해당 유해성의 반도체 정답과 무관하게 동일한 구조 profile 사용. A/B/C의 PN SVC는 deterministic이며 seed 42,43,44 반복은 기존 스키마 호환용으로, 독립 반복 실험이 아님. D에서만 seed별 표본 변화. 4 설정 × 4 endpoint × 3 seed = 48 model files; A/B/C는 12 unique fits(36 files), D는 12 random fits.
primary contrast C-A 사전 고정. B와 D는 보조 비교. 평가 결과를 보고 weight 강도, subset 비율, 임계값, 모델, 유해성별 방법을 선택하거나 바꾸지 않는다. 반도체 구조는 적응에 사용하므로 transductive domain adaptation; 참조 라벨이 학습이나 임계값에 사용되지 않지만 산업군 완전 블라인드/독립 외부검증 아님. 역사적 평가집합 반복 사용에 따른 탐색적 연구라는 한계 유지.

## 평가
일반 validation에서 기존 AD 0.4, empirical precision 0.8, 최소 10개 판정 임계값 설정. 양성 검토 후보 또는 보류만 출력. 검증집합에서 기준을 만족한다고 반도체에서 precision 80%가 보장되는 것은 아님.
일반 개발평가와 반도체 평가에 AUC, AP, recall, precision, coverage, AD 및 top10% precision. A baseline의 모든 평가 예측과 AD/판정은 동결 v1.7과 1e-8 허용 오차 안에서 일치해야 함. 실제 국내 미확인 subset은 domestic_status=endpoint_not_listed, domestic_label=U, candidate_reference P/N 및 NITE 출처를 요구, component/endpoint별 중복 제거. 누락 P 재탐지 건수 및 정밀도, 판정 보류, 적용범위. 전체/국내 gap subset 검토 예산 10/20/30/50/100%의 양성 검토 기대 건수(동점 평균), 무작위 기대, recall/precision/enrichment. 참조자료에서의 후향적 평가이며 실제 새 독성을 발견했다고 주장하지 않는다. 실제 해외 자료 존재 시 조회가 우선.
Primary paired group bootstrap 5000회, 반도체 component를 모든 endpoint에 걸쳐 공동 재표집하여 C-A macro ROC-AUC 차이의 95% CI. A/C 반복 seed는 평균 점수 사용. 클래스 부재 draw 제외, 유효 횟수 보고. 전체 네 유해성 모두 양/비분류 후보가 존재하지 않으면 macro 미산출. 고정 적합 모델의 표본 불확실성만 반영, 재학습 불확실성 없음.
성능 개선 목표(AUC .8 등)는 보장된 기준이 아님. AUC/recall 개선 및 정밀도 저하 여부, 국내 gap 효과, 클래스 불균형, CI를 함께 검토. B만 좋아지면 secondary exploratory finding으로 분류. 개선이 없으면 결론을 바꾸거나 반복 탐색하지 않는다.

## 실행 (기존 chemprop 환경, 기존 v1.7 성공 폴더 그대로)
PowerShell:

```powershell
cd F:\semiconducterqsar
git pull --ff-only
conda activate chemprop
python -m py_compile research/kosha_msds/semiconductor_domain.py
python research/kosha_msds/semiconductor_domain.py smoke
python research/kosha_msds/semiconductor_domain.py audit
python research/kosha_msds/semiconductor_domain.py train
python research/kosha_msds/semiconductor_domain.py evaluate
```

GPU/신규 라이브러리/네트워크 수집 불필요. v1.7 원본 위치/환경/해시 유지. 원래 run이 다르면 audit에서 --source-run 지정. 새로운 run 명칭 사용 시 audit/train/evaluate 모두 --run semiconductor_domain_v18_retry 등 동일 지정. 단계별 lock 파일로 재실행 방지, 오류 시 로그 확인하고 임의 삭제/패키지 재설치 금지.

결과 ZIP:

```powershell
$dir = "outputs/kosha_msds/semiconductor_domain_v18"
Compress-Archive -Path "$dir/audit_manifest.json","$dir/audit_counts.csv","$dir/training_counts.csv","$dir/validation_*.csv","$dir/training_manifest.json","$dir/evaluation_*.csv","$dir/evaluation_manifest.json","$dir/domestic_gap_metrics.csv","$dir/budget_metrics.csv","$dir/paired_bootstrap.json" -DestinationPath "semiconductor_domain_v18.zip" -Force
```

원본 target_profile, source_weights, 모델 및 원천자료 로컬 보관. 본 구축 시 기존 v1.7 ZIP의 selection/overall/predictions/triage를 직접 확인하였으나, v1.8 코드의 사용자 환경 실행 및 실제 성능은 미확인. Smoke에는 단위 가중치 SVM 동등성, class mass, 구조 profile label invariance, paired bootstrap의 synthetic 검증 포함. 
