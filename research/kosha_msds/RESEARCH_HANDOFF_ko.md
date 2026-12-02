# KM-RET 연구 인수인계 (2026-11-30)

새 ChatGPT 대화에서 이 파일과 OPTIMIZATION_PROTOCOL_ko.md를 먼저 읽고, 사용자가 제출한 최신 실제 ZIP 결과를 직접 확인한 뒤 이어간다. 과거 문구나 파일명만으로 실행 성공/수치를 추정하지 않는다. 저장소 goindoll97-cloud/industryqsar, main, research/kosha_msds. Windows PowerShell D:\semiconducterqsar, conda chemprop(기존) / ghsfm(v1.1 사전학습), KOSHA API 키는 로컬 .env의 KOSHA_MSDS_SERVICE_KEY. 키/원본 자료/개인정보를 GitHub에 올리지 않는다.

## 1. 연구 목표 및 사용자 결정
구조 기반 AI/QSAR을 이용하여 KOSHA MSDS 제2항의 잠재적 GHS 건강유해성 정보 공백을 스크리닝하고 규제적 근거 검토의 우선순위를 제시한다. 핵심 범위 발암성, 생식세포변이원성, 생식독성, 반복노출 표적장기독성(STOT-RE); 혈액/조혈계 표적장기 자료는 별도 보조 분석. 모델은 구조(SMILES/분자표현)만 입력, 분류정보는 학습 target 및 예측 후 대조용. 실제 위해성/노출 인과/법적 자동 분류/영업비밀 성분 추론을 목표로 하지 않는다.

**사용자가 명확히 선택한 방향:** 항목별 최고 알고리즘 조합을 만들지 않고 4항목 전체 성능이 가장 높은 단일 알고리즘/자료 조합을 선정. Single-task가 우승하면 동일 알고리즘의 4개 독립 학습 모델, multi-task는 한 공유 모델의 4출력. 딥러닝이 반드시 이겨야 하는 것은 아니다. 기존 분류 세부 구분(1,1A,1B,2)은 원천에 보존하고 각 endpoint P로 통합. P는 양성 분류 후보, N은 명시적 비분류 후보(안전/확정 음성 아님), U는 미확인. 원천 U와 예측 abstain U 구분. U를 일괄 음성화 금지. 근거 부족·분류 충돌·구조 부적격은 hold. NITE 비분류 근거는 시험/WOE/read-across 등을 수동 검토해 확정 여부 분리.

## 2. 완료된 버전 및 실제 결과
수치는 2026-11-30 사용자 업로드 ZIP 내 manifest/summary/metrics에서 확인한 결과이며 구조/학습자료의 확정 독성 검증을 뜻하지 않는다.
| 버전 | 실제 파일 / 상태 | 주요 결과 |
|---|---|---|
| v0.7 | qsar_dataset_v07.zip | KOSHA 구조 2725 CAS, NITE 2412 CAS, train 그룹 3021, 평가 336 CAS/335 그룹/536 행, 확정 N 0 |
| v0.8 | screening_v08.zip | 60 모델, fit/val/eval component 2274/608/333, 학습 후보 행 P2193/N835/U10489; 평가 대표 534 endpoint-component 행. RF/SVM/XGB, Tanimoto, OneClass, Bagging PU |
| v0.9 | graph_benchmark_v09.zip | 24 ML + 24 DL, MLP/GCN/AttentiveFP, Chemprop 보류. 단일 seed |
| v1.0 | overall_benchmark_v10.zip | 11 모델 유형, 22 source/algorithm 조합, 192 모델, 3 seed; MT 학습 도입. 검증 및 평가 각각 264 endpoint 기록 |
| v1.1 | foundation_benchmark_v11.zip | 신규 8 유형, 156 모델, 누적 유형19/조합38/모델348, 1603 고유 SMILES 임베딩, 신규 검증/평가 각각 192 endpoint 기록 |
| v1.2 | optimization_benchmark.py | 코드 및 연구 설계 구축; 사용자 실제 audit/test/train/evaluate 실행 결과 대기 |

v1.1 실제 순위(국내외 통합 학습, 3 seed macro 평균):
| 알고리즘 | validation AUC | development AUC | development AP |
|---|---:|---:|---:|
| RF | .827572 | .689468 | .642475 |
| SVM | .824993 | .706612 | .647473 |
| ChemBERTa-SVM | .818026 | .732489 | .653937 |
| ChemBERTa-RF | .792861 | .713431 | .654615 |
| MoLFormer-SVM | .814528 | .669338 | .636648 |
| MT-GCN | .758465 | .681173 | .677189 |

기존 validation 기준 1위 통합 RF, 기존 개발평가 AUC 최고 통합 ChemBERTa-SVM, AP 및 top10% precision 유력 MT-GCN(.677189/.777280). 절대로 기존 평가를 보고 최종 모델을 확정하지 않는다. 위 수치는 새 v1.2 충돌 제거 cohort와 직접 비교 불가. v1.1 encoder: MoLFormer XL-both-10pct 768-d, ChemBERTa-77M-MLM 384-d. 양쪽 unknown token 구조0; ChemBERTa 분리 간 동일 토큰 구조41(학습16/검증9/평가16), 동일 임베딩 구조6. 토큰화 정보 손실 주의. 공개 체크포인트 원래 사전학습과 평가 구조 중복 가능. 새로운 encoder 추가보다 최적화·검증 우선.

업로드 ZIP SHA256(파일 식별용; 로컬 원본 CSV 해시는 각 manifest에 기록):
- qsar_dataset_v07: ba6b5d974e0540622b9a5ee6f2fe429d1a64115a57fc40d0b20a3a4ed0119ca0
- screening_v08: 51ad79548a88760f3c10f17cbae0a8c2f07f1994bfcf53df9d1c8af509ee3167
- graph_benchmark_v09: abba474766c19264fc53fc97df6ca14effd63c350c065642b6f68eca7f5488f4
- overall_benchmark_v10: f8294215eb8bab1b1159b653f9e866d5562a23a15e8941f8430c578fd8e95230
- foundation_benchmark_v11: 205a5e48b8349a9ecbbc352b7610b261e27070dd99322165286670e42f578357

## 3. 현재 데이터·방법론 한계
- v0.7 평가 원천 NITE, 국내 MSDS 공백 후보. 이미 여러 차례 열어 본 개발용 평가이며 독립 외부 테스트 아님. source 비교는 표본수, 라벨 분포 및 원천에 의한 confounding 가능. 국내 N 확정 없음.
- v0.8 구조 component는 CAS/group/connectivity/identical Morgan fingerprint의 전이적 합집합. nonempty scaffold를 fit/val 분리에 이용. v0.8 fit-eval scaffold 중복이 있었으므로 완전 신규 scaffold 검증 아님. 3 seed 반복은 동일 split에서 학습 변동만 반영. 
- v1.0 통합 fit P/N: 발암323/166, 변이원186/349, 생식426/129, STOT633/17. 내부 validation STOT N7, 개발평가 N11뿐. 평가 4항목 P/N: 27/39,21/163,86/37,150/11. AP/precision은 prevalence 영향, ROC-AUC만으로 현장 screening 품질 보장 불가.
- score는 실제 독성 확률 아님. Morgan similarity AD>=.4, validation empirical precision>=.8 및 support>=10으로 P/N 후보 문턱 설정. U=판정 보류. 양성 recall 및 N false-negative/coverage 보고. 문턱은 독립 교정 필요. 특히 STOT의 높은 AP는 prevalence 영향을 받음. 모델/threshold 선택 후 신규 자료에서 확인.
- 데이터 또는 모델의 원본 체크포인트가 업로드 ZIP에 포함되지 않은 경우 체크포인트 재학습 검증했다고 쓰지 않는다. v1.2 코드 신규 전체 실행 검증은 아직 안 됨.

## 4. 바로 다음 실행 및 결과 분석
OPTIMIZATION_PROTOCOL_ko.md의 명령 실행. 기존 v0.7/v0.8/v1.0/v1.1 및 원래 foundation_embeddings_v11/chemberta의 NPZ/token audit/manifest 유지. v1.2 common collision purge 및 3-fold scaffold CV로 7개 후보의 공통 hyperparameter 최적화, 최종 3 seed 반복, validation에서 overall 하나 선택, 개발평가 별도 실행. 사용자 결과 ZIP optimization_benchmark_v12.zip 요청. 실제 ZIP 열어 cohort/결과 수치/해시/selection 검토, fold간 구조/표현/scaffold 격리, fold별 class counts 및 trial0 대비 best CV 변화, validation vs development 변화, macro AP/recall/top-k/coverage, N false-negative, training loss 확인. 원본 임베딩이 없으면 직접 검증 범위를 명시한다.

## 5. 후속 로드맵 — 아직 완료하지 않음
A. v1.2 최적화 및 복합 표현 실험. 신규 후보 무한 확장 금지.
B. 전체 적격 자료 활용 실험: supervised B_NITE P/N 및 C_combined P/N, 국내 A_KOSHA P/U, 국내외 P/N/U(PNU/준지도) 비교. 기존 v0.8 PU baseline 유지. U는 pseudo-negative 확정 금지; PU class-prior/SCAR 가정 및 불확실성 민감도 검토, verified N과 후보 N 구분. 분자 encoder cache를 적격 U 구조까지 새로 확장해야 하며 모든 split 및 token collision 관리 재구축. U의 학습 사용은 오직 train component, held-out U는 학습 금지. A/B/C/D 공통 평가에서 비교; source/규모 효과는 별도 비교.
C. 전체 단일 알고리즘의 사전 지정 종합 선정: 현재 개발 실험의 주 기준 macro ROC-AUC, 동률 macro AP. 연구 목적상 recall/top-k 및 오판/coverage 제약을 신규 검증자료 열기 전에 확정. 필요시 nested scaffold CV 및 그룹 bootstrap, 동일 그룹 paired 비교; 검증 재사용 편향 설명.
D. 독립 외부 검증 및 라벨 검토: 신규 출처/시점/물질을 확보하고 분류 근거를 확인, 기존 CAS/connectivity/fp/scaffold 및 사전학습 표현 중복 점검; 평가셋으로 모델/문턱 조정 금지. 실제 hazard omission 여부는 법적 분류가 아니라 전문가 근거 검토 대상으로 보고.
E. 최적 알고리즘 확정 후 전체 적격 개발자료(이전 fit+val, 필요한 경우 이미 탐색에 사용된 자료를 명시적으로 개발로 전환) 재학습. 독립 테스트는 학습/교정에서 완전히 제외. 실사용 threshold는 out-of-fold 또는 별도 calibration. 신규 물질 inference CLI, P/N/U와 근거/AD/우선순위, XAI(부분구조/SHAP 등; 인과 근거 아님), 재현성 문서. v2.0 실무 screening framework.
F. 연구 제목 후보: 분자구조 기반 AI를 활용한 화학물질의 잠재적 GHS 유해성 스크리닝 및 규제적 검토 우선순위 평가체계 개발. 연구 결과의 핵심은 분자표현/학습방식 공정 비교, 미확인 정보 활용 및 독립 검증에 있음.

## 6. 새 대화 시작 문장
"GitHub goindoll97-cloud/industryqsar의 main 브랜치 research/kosha_msds/RESEARCH_HANDOFF_ko.md와 OPTIMIZATION_PROTOCOL_ko.md를 먼저 읽고, KM-RET 연구를 현재 단계부터 이어가 줘. 유해성별 모델 조합 대신 네 항목 전체 성능 기준 단일 알고리즘을 선정하고, 업로드한 최신 결과를 직접 검증해 줘."

위 파일은 연구 현황·결정사항의 기준점이며 실제 실행 후 최신 결과 및 다음 작업에 맞게 갱신한다.

## 7. 최신 업데이트 (2026-11-30, v1.2 실제 결과 확인 / v1.3 구축)
이 절은 위의 v1.2 결과 대기 상태를 대체한다. 사용자 업로드 `optimization_benchmark_v12(1).zip` 내부 15개 결과 파일을 직접 검사함. 168 trials, 2016 CV endpoint records, 150 최종 모델 manifest, validation/development 각각 168 metrics 및 21084/22428 prediction records. SHA256 및 ROC-AUC/AP 재계산 일치. v1.2 내부 검증 기준 잠정 1위 C_combined Morgan-SVM (.827622), 2위 C_combined Hybrid-SVM (.825069); 개발평가 AUC .707988/.733658이나 개발평가로 재선정하지 않음. STOT-RE N 후보 부족 및 변이원성 양성의 N 판정 문제 지속. 원본 모델 및 임베딩 자체 재현성은 확인 못함.
다음 실행은 `ALL_DATA_PROTOCOL_ko.md`의 v1.3 절차. `all_data_benchmark.py`를 main에 추가함. 39 algorithm/source/regime 조합, 468 model/ensemble bundles 계획. 국내외 적격 P/N/U, 세 SVM 표현 및 Morgan-RF, legacy bagging PU baseline. U 전부는 신규 PU/PNU의 적격 train U에 한정, weak contrast로 사용. 독립 테스트 없음. 사용자 환경에서 smoke/audit/train/evaluate 실행 전이며 실제 v1.3 결과 없음. 최신 결과 ZIP `all_data_benchmark_v13.zip` 요청. 이후 독립 외부 검증 및 확정 라벨/문턱 검토. 새 대화에서는 이 문서 및 ALL_DATA_PROTOCOL_ko.md를 먼저 읽고 실제 제출 ZIP을 확인한다.

## 8. 최신 업데이트 (v1.3 실제 결과 확인 / v1.4 외부 검증 준비)
사용자 업로드 all_data_benchmark_v13.zip (SHA256 4899a9b6f35e0cdcbba732d75adf75a28b920b09fab295c129d568eb4567b604) 13개 파일 직접 분석. 39 조합, 468 model bundles, 1800 base fits 기록, 121212 prediction rows, AUC/AP 및 해시 검증 완료. 기존 v1.2 결과 해시 일치. C_combined fit P/N/U=1527/651/6621, STOT-RE N=15. PNU25 Morgan-SVM validation .835725, development .702780; 동일 알고리즘 PN .828912/.705354. Paired representation-group bootstrap 구간 두 단계 모두 0 포함. U 추가 효과 확증되지 않음, bagging/weighting 차이 주의. N 판정 오류 지속. 원본 모델/임베딩은 미제출. 새 계획: EXTERNAL_VALIDATION_PROTOCOL_ko.md 및 external_validation_prepare.py. 외부 자료를 보기 전 v1.3 validation 1위 PNU25 Morgan-SVM과 PN 대조를 잠정 고정하고 P/U screening만 허용. v1.4a lock 및 구조 audit 코드만 구현, 사용자 로컬 실행 미확인. ECHA Annex VI 공식 Excel 원본 확보 요청; 신규 CAS/구조/근거 독립성 및 endpoint-specific P/N 근거 심사 필요. 비분류 항목 누락은 U. 독립 표본 규모/평가 기준 확정 및 inference는 자료 확인 뒤 진행, 외부 검증 완료 아님. 이후 대화에서는 본 최신 절과 EXTERNAL_VALIDATION_PROTOCOL_ko.md 먼저 읽고 실제 자료를 분석한다.

## 9. 최신 연구 방향 (2026-12-01, v1.5 반도체 산업군 홀드아웃 우선)
사용자가 일반 화학물질 KOSHA+NITE GHS 데이터로 학습하고 반도체 관련 물질을 전부 학습/내부 검증에서 제외한 뒤 예측 성능 및 검토 우선순위를 평가하는 방향을 선택했다. 기존 v1.4 ECHA 독립검증 준비는 보존. 실제 공개 원본 `data/supplementary/hematotoxicity_v18/dataset_B_semiconductor_249.csv` 249행/249 CAS(체크섬 정상), 잠정 단일성분 유기 134/범위 외114/구조 미확인1 직접 확인. 모두 실제 대체 후보/현재 사용물질로 확정된 것은 아님. 기존 혈액독성 라벨 사용 금지. v1.3 cohort/pool audit 및 v0.7 원천 ledger에서 CAS/구조/동일 fingerprint/기존 표현 그룹 연결을 전수 차단하고 일반 fit/validation/development evaluation에서 제거한다. Morgan-SVM PNU25 주 모델, PN 대조, 같은 설정 4 endpoint × 3 seed 총 24 model bundles 새 학습. 반도체 후보 P/N 참조는 동일 CAS/구조 원천 분류 대조, U/근거부족은 별도 예측 및 검토 우선순위. N 출력 금지, P/U만. 반도체 test로 모델 또는 threshold 선정 금지. Strict-scaffold 별도 민감도. 이전에 탐색한 역사적 panel이므로 완전 독립 외부검증 아님. v1.5 코드 `semiconductor_holdout.py`, 방법/PowerShell 절차 `SEMICONDUCTOR_HOLDOUT_PROTOCOL_ko.md` main에 추가. 신규 실제 실행 결과 없음, 로컬 smoke/audit부터 실행. 결과 ZIP `semiconductor_holdout_v15.zip` 제출 요청. audit에 TRAIN BLOCKED 표시되면 실행 중단 및 audit 결과 공유. 최종 목적은 산업용 후보의 건강유해성 검토 우선순위이며 안전한 대체물질 판정이나 실제 위해도 예측이 아님. 다음 대화에서 이 절과 SEMICONDUCTOR_HOLDOUT_PROTOCOL_ko.md를 먼저 읽고 사용자 실제 ZIP 검증부터 진행.

## 10. 최신 연구 방향 (2026-12-01, v1.6 Harada-inspired 개선)
앞선 사용자 제출 v1.5 ZIP 분석에서 보고한 결과: 기존 249종 제외, 예측 133종, 후보 참조 82종/187 endpoint records(P147/N40), 일반 fit P/N/U=1467/629/6465(8561), PN/PNU25 일반 validation .8338/.8335, 일반 development .7219/.6997, semiconductor .6781/.7005; PNU25의 개선은 확증되지 않음(보고된 paired bootstrap 95% interval -0.0619~+0.1092). PNU25 우선 검토 55종/82 records은 확인된 독성이 아님. 실제 source/label 독립성 및 N 부족 한계. 사용자는 Harada 방식 반영 및 논문 구조 단순화를 요청. `semiconductor_harada.py`와 `SEMICONDUCTOR_HARADA_PROTOCOL_ko.md` main에 추가. v1.5 공통 홀드아웃을 기반으로 Morgan-SVM / frozen ChemBERTa-SVM / full fine-tuning canonical / full fine-tuning randomized, 후자 두 모델의 TTA inference. PN/PNU25 각각, 총 12 configurations, 96 bundles(48 neural, 48 SVM); TTA 추가 학습 없음. 분자별 최대10 unique SMILES, epoch당 1 view 순환, weighted BCE(PN .5/.5; PNU .5/.375/.125), 전체 encoder trainable. canonical/random token collision 및 frozen embedding collision 감사, 공통 cohort 감소 시 대조군도 재학습. 고정 encoder revision 및 하이퍼파라미터, 일반 validation macro ROC-AUC/AP 기준 공통 모델 하나 선정, 기존 semiconductor 평가로 재선정 금지. Harada 개념 응용이지 동일 모델 재현 아님. 논문 본문은 데이터 구축/모델 비교/반도체 적용 세 단계; ablation 및 이전 버전 상세는 supplement. 모델 개발 무한 확대 대신 이 실험 이후 신규 독립 검증과 근거 검토를 우선. 현재 GitHub 코드 구축/정적 검토만 완료, 실제 실행 미확인. 기존 성공 환경 chemprop, smoke/probe/audit/train/evaluate, 결과 semiconductor_harada_v16.zip 요청. 오류 또는 TRAIN BLOCKED이면 로그 공유. 다음 대화는 이 절 및 SEMICONDUCTOR_HARADA_PROTOCOL_ko.md를 먼저 읽고 실제 ZIP 확인부터 진행.

## 11. 최신 연구 방향 (2026-12-01, v1.6 결과 / v1.7 EU 데이터 확대)
사용자 v1.6 결과에서 보고된 96개 모델 묶음 및 12 설정 비교: 기존 Morgan-SVM PN/PNU25 validation .833758/.833503, general development .721942/.699656, semiconductor .678052/.700473. ChemBERTa 전체 fine-tuning 최고 내부검증 .7123, 반도체 .6031, 증강/TTA 일관 개선 없음. 고정 사전 선정 기준 PN Morgan-SVM; PNU25 반도체 성능 개선 통계적 확증 없음. 알고리즘 확대 종료, 데이터 중심 개선으로 전환. v1.6 한계: 설정상 충분한 최적화 미확정, Harada 정확 재현 아님. 논문에서는 주 비교를 중심으로 상세 알고리즘/증강 실험 supplement. 사용자 제출 ATP23 workbook 실제 열/날짜 직접 확인: SHA256 2a273b00c0bb97c58989964cfce1a622e5a6129fd04e5455e050a8939b6fce8f, ATP23 4441/History6281, cutoff 2026-12-01 active4419 (future32, prior10 restored), target P CAS1598. 이전 ZIP 목록 기준 엄격한 entry 필터 뒤 신규 collection 대상 최대411 CAS/587 endpoint records; 전체 원천 CAS 및 구조 추가 심사 후 감소. 원본 및 파생표는 공개 GitHub에 업로드하지 않음. 신규 `semiconductor_echa.py`와 `SEMICONDUCTOR_ECHA_PROTOCOL_ko.md` main 구축. v1.7 = baseline/ECHA 신규 P 추가 × PN/PNU25 × 4 endpoint × 3 seed = 48 bundles. 기존 v1.5 fit/validation/general_evaluation/panel 고정; EU 신규 P만 추가, 미분류는 N/U로 학습 추가 금지. 원래 v0.7 5 source files hash 확인, 전체 CAS 및 구조/tautomer/fingerprint 및 기존 group/반도체 전체249 CAS 차단. PubChem 단일 CID·exact synonym·InChIKey 및 RDKit 감사, notes/complex/multiple index/ambiguous structures hold. 기존 N-EU P 불일치 기록만 하고 기존 cohort 변경 없음. 신규 P 후보는 전문가 확인 전 잠정 라벨; 실제 EU 음성 부족 해소 아님. 독립 외부검증 아직 없음. 사용자 환경 전체 코드/네트워크 실행 미확인; 먼저 smoke/probe/prepare/collect/audit. `semiconductor_echa_v17_audit.zip` 요약 제출 후 후보 검토 및 --accept-candidates train/evaluate. 원본은 data/private/echa/annex_vi_clp_table_atp23_en.xlsx, .gitignore 적용. 다음 대화는 이 절과 SEMICONDUCTOR_ECHA_PROTOCOL_ko.md를 읽고 실제 audit ZIP 확인부터 진행.

## 12. 최종 연구 방향 및 v1.8 도메인 적응 실험 (2026-12-02)
사용자는 추가 데이터 수집 중단, 한 가지 명확한 논문 메시지를 선호. 현재 목표는 '대상 산업의 화학적 구조 특성을 고려하면 일반 QSAR보다 반도체 건강유해성 정보 공백을 더 효과적으로 보완할 수 있는가?'이다. 단순 관리 우선순위, P/N/U 및 홀드아웃 자체를 독창성으로 주장하지 않는다. v1.7 최종 결과 ZIP 직접 확인: EU 추가 PN 선정, validation macro AUC .835457, 일반 개발 .723527, 반도체 .714068, AP .868263, macro recall .404788. EU 추가 PNU25 반도체 .725189이나 validation 낮음 .822037. 실제 국내 미수록(NITE 참조 확인 전) 후보 group-endpoint 57건, P/N=3/2,3/15,13/3,17/1. 평가셋 작고 양성 편향, 이전 반복 사용으로 독립 외부검증 아님. 호주 AICIS 원본은 확보했으나 추가 수집 및 학습 편입 중지. v1.8 신규 semiconductor_domain.py, SEMICONDUCTOR_DOMAIN_PROTOCOL_ko.md main 구축. v1.7 EU added PN 및 Morgan-SVM 고정. A global / B target similarity top50% within class min10 / C target similarity weighted all (within-class percentile .5~1.5, class mean1) / D size-matched random subset control. Similarity = mean top5 Tanimoto to unlabeled target unique components. C-A primary fixed; no target label tuning/selection, transductive historical panel only. 48 files, deterministic A/B/C repetitions not independent. v17 baseline prediction parity required; gap subset, budget, 5000 paired group bootstrap. No new data, GPU or algorithm. v1.8 actual run not verified yet. User F:\semiconducterqsar, run smoke/audit/train/evaluate; final semiconductor_domain_v18.zip. If improvement absent, report limitation rather than repeatedly tuning historical panel. See protocol for exact commands.

## 13. v1.9 연구 방향 (2026-12-02) — U를 문제 아닌 학습 자원으로
사용자 요청: 네 가지 유해성 동시 학습, 미확인 물질 최대 활용, 하나의 명확한 논문 메시지. 추가 데이터 수집 금지, 현재 경로 D:\semiconducterqsar. v1.8 보고 결과 C vs A panel .714781/.714068, gap 양성 14/36 동일, 유의 개선 없음. v1.5 사용자 ZIP cohort.csv 실제 집계: 8561 fit records, 2181 exact SMILES, 2151 components, 981 any PN, 780 any PN and explicit U, 1200 no PN, 1171 all four U. v1.7 adds 225 CAS/275 P (P1742 N629 U6465); exact final matrix locally computed; NITE source provides existing N; no AU additions. User wants solve scarcity, not merely describe. v1.9 semiconductor_multitask.py and SEMICONDUCTOR_MULTITASK_PROTOCOL_ko.md added. A frozen SVM; B single-task MLP; C masked multitask 4 heads; D masked Morgan SSL on labeled structures then C; E SSL on all fit structures incl U-only then C. Primary E-D matched pretrain steps, secondary E-C/C-B/E-A. No U=negative or pseudo-labels. Exact input SMILES matrix (P,N,U,absent); strict fit/holdout CAS/component/SMILES/fingerprint separation, no target pretrain. 60 SSL, 80 supervised epochs; checkpoint 20/40/60/80 common validation macro across endpoints+seeds, overall one method; 33 selected models, 96 total artifacts. Thresholds and AD fixed as v1.7; actual gap and paired bootstrap, v1.7 parity. No independent external test. v1.5 fingerprint isolation verified; objective gradient checked on synthetic tensors; full v1.9 smoke/train/evaluate in user environment pending. Run smoke/audit/train/evaluate and return semiconductor_multitask_v19.zip. See protocol.

## 14. v2.0 연구방향 (2026-12-02) — 학습 폭넓게, 최종 혈액독성 하나
사용자 승인: 혈액독성 중심으로 최종 목적 좁히고 전체 GHS/장기/시험정보 보조학습. 다른 독성 P를 혈액 N으로 취급 금지. v1.9 결과에서 E 전체 SSL panel .6911 vs SVM .7141; 최종 SVM selection. 사용자 업로드 list_all_rationale_e.xlsx 실제 SHA e57ac6c4b6d8f105f913c6a94827888920f3605c3869b2f9370d30235bb68789. 직접 XML 분석 STOT-RE 5595 역사행; latest single CAS/year 예비 blood-category P/global STOT Not classified N fit170/11 validation35/5 general34/7 panel15/5, exact identity 및 component dedup 전. v2.0 semiconductor_blood.py, SEMICONDUCTOR_BLOOD_PROTOCOL_ko.md main 구축. Target blood/hematopoietic GHS STOT-RE, not leukemia. N global explicit Not classified proxy or manual reviewed adequate blood-specific N; other organ P never N. Exact v0.6 evidence hash + v0.7 exact CAS/SMILES ledger + v1.7 split locks. M0 SVM, M1 single MLP, M2 organ MTL, M3 + four GHS, M4 + reviewed assays. Audit evidence candidates and review CSV FIRST; no automatic trial labels; user submits semiconductor_blood_v20_audit.zip. Review P/N with notes; freeze after review, no eligible tasks/fit or val insufficient -> block. Target validation-only common model selection, early epochs 5/10/20/40, 3 seeds; primary M4-M3, component bootstrap, panel exploratory. Keep raw evidence local/GitHub code only. User D:\semiconducterqsar, chemprop. End-to-end unverified. See protocol. 

## 15. v2.1 — NIST 공식 반도체 모집단만 사용 (2026-12-02)
사용자 요청: 일반 산업 대상 8110/1004/903 제외, 반도체 사용 출처 확인 필수. NIST-CPO/EA-001 2024 Table D-1 185 CAS, 기존 249 중복98(45 ledger structure match, 53 hold), 신규87. PDF CAS/page 전수 185/185 일치. CSV SHA cdb26503a1e024add35812e5a8e56a8b709d8d18d268fa69421041b9e33242a9. NIST185만 우선 모집단, 기존 249 exclusion anchors 유지. v2.0 freeze 사용, all NIST CAS/structure components 전이 차단 후 M0 SVM fixed baseline refit, 기존 exact v2.0 blood P/N만 reference, U not negative. 원문-등록 구조 manual review gate, missing optional PubChem identity only. 신규 모델 개선과 대상 변경 분리. 코드 semiconductor_nist_v21.py 및 SEMICONDUCTOR_NIST_V21_PROTOCOL_ko.md. 사용자 먼저 audit ZIP 제출, freeze/run은 review 이후. v2.0 전체 실행 완료, M0 panel .9000/general .8698, M4 val .8048 selected; panel 10P/5N, 모든 모델 abstain, AD/min-support 제한. v2.1 사용자 환경 미실행. 기존 실험 잠금 유지.
