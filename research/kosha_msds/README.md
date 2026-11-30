# KM-RET v1.2 — Hybrid Representation & Hyperparameter Optimization

**새 대화 / 연구 인수인계:** [RESEARCH_HANDOFF_ko.md](RESEARCH_HANDOFF_ko.md) — 연구 목표, 사용자 결정, v0.7~v1.1 실제 결과 및 해시, 데이터 원칙, 후속 로드맵과 새 대화 시작 문장.

**현재 실험:** [OPTIMIZATION_PROTOCOL_ko.md](OPTIMIZATION_PROTOCOL_ko.md) — 동일 충돌 제거 cohort, 학습자료 내부 3-fold scaffold CV, Optuna, Morgan/ChemBERTa/Hybrid RF·SVM 및 MT-GCN, 전체 4개 항목 기준 단일 알고리즘 선정. 기존 독립 평가 한계 유지. 코드 구축 단계이며 실행 결과는 아직 미확인.

# KM-RET v1.1 — Frozen Molecular Foundation Model Benchmark

**실행 안내:** [FOUNDATION_BENCHMARK_PROTOCOL_ko.md](FOUNDATION_BENCHMARK_PROTOCOL_ko.md). MoLFormer 및 ChemBERTa-2 임베딩에 RF/SVM/MLP/MT-MLP를 적용하여 기존 v1.0과 동일한 4개 유해성·3 seed 조건으로 비교한다. 임베딩 캐시와 모델 선정 및 개발평가를 분리한다. MoLFormer custom code 사용은 명시적으로 허용해야 한다. 후보 라벨 및 독립 검증 한계 유지.

# KM-RET v1.0 — Overall Model Selection & Multi-task Benchmark

**실행 안내:** [OVERALL_BENCHMARK_PROTOCOL_ko.md](OVERALL_BENCHMARK_PROTOCOL_ko.md). 동일한 데이터 분리에서 11개 알고리즘 유형(RF/SVM/XGB, single 및 multi-task MLP/GCN/GINE/AttentiveFP)을 3 seed로 비교한다. 전체 4개 항목 macro ROC-AUC 기반 내부 검증 순위로 알고리즘·출처 조합 하나를 선정한 후 기존 개발용 평가를 별도 실행한다. 후보 라벨 및 독립 검증 한계 유지.

# KM-RET v0.9 — Machine Learning vs Graph Deep Learning

**실행 안내:** [GRAPH_BENCHMARK_PROTOCOL_ko.md](GRAPH_BENCHMARK_PROTOCOL_ko.md). v0.8과 동일한 P/N 후보 학습/검증/평가 분리에서 RF/SVM/XGBoost와 MLP/GCN/AttentiveFP/Chemprop v2를 비교한다. 기존 PU 모델은 참고군이며 다중과제 및 파운데이션 모델은 후속 실험이다.

# KM-RET v0.8 — GHS 스크리닝 학습 및 추론

**실행 안내:** [SCREENING_MODEL_PROTOCOL_ko.md](SCREENING_MODEL_PROTOCOL_ko.md). 항목별 P/N 후보와 P/U 학습, 동일 fingerprint 격리, 골격 기반 검증 분리, 모델 저장·추론 및 P/N 후보/U 판정. 후보 라벨 성능은 독성 확정 또는 법적 분류를 의미하지 않는다.

# KM-RET v0.7 — QSAR 후보 데이터셋 구축

**실행 안내:** [QSAR_DATASET_PROTOCOL_ko.md](QSAR_DATASET_PROTOCOL_ko.md). 기존 데이터 보존, 구조 그룹 기반 격리, 분류 후보/근거 검토, 기초 Tanimoto 비교, NITE 기반 별도 국내 확대군. 최종 독성 라벨 및 외부검증은 미확정.

# KM-RET v0.6 — 독성 분류 근거 결합 및 외부 검증 후보 감사

**실행 안내:** [NITE_EVIDENCE_PROTOCOL_ko.md](NITE_EVIDENCE_PROTOCOL_ko.md). 기존 국내·일본 자료 보존, 분류 근거 연결, 표적장기 후보 추출, 정확 CAS 조회 및 잠정 구조 중복 감사. 최종 독성 라벨이나 모델은 아직 확정하지 않는다.

# KM-RET v0.5 — 일본 NITE GHS 외부 검증 후보 구축

**NITE 원자료 수집 및 실행 안내:** [NITE_PROTOCOL_ko.md](NITE_PROTOCOL_ko.md). 국내 GHS 자료와 별개로 일본 정부 분류 원본 및 근거 파일을 보존하고 분류 후보를 추출·비교한다. 실제 원본 파싱 검증 및 외부집합 확정은 후속 단계이다.

# KM-RET v0.4 — 한국 GHS 유해성 정보 공백 탐지

**신규 연구 방향 및 실행 명령:** [GHS_GAP_PROTOCOL_ko.md](GHS_GAP_PROTOCOL_ko.md). 기존 500종 및 후보 4,195종을 재사용하고 MSDS 2번의 CMR·STOT-RE를 우선 수집한다. 기존 v0.3 수집 방법과 혈액독성 연구는 보존한다. 분류 미기재는 음성이 아니다. 해외 자료 정규화 및 모델 개발은 후속 단계이다.

## 이전 v0.3 연구 기록

## v0.3 — 500종 확대 수집 (2026-11-29)

기존 56종은 pilot_v01에 그대로 유지한다. 신규 연구 데이터는 expanded_500_v03에서 관리한다. 기존 A323/B101/NITE 집합을 선정에 사용하지 않는다. 먼저 독성정보를 읽지 않고 KOSHA 목록에서 CAS 체크섬이 유효한 물질을 선별한다. 초기 56종(검색 확인된 경우)을 포함하고 40개 한글 화학물질명 검색어별 최대 3페이지(페이지당 100건 요청)에서 해시 기반 순서와 그룹 순환 방식으로 500개 고유 CAS를 선정한다. 결과 순서가 고정된 동일 검색 스냅샷에 대해 재현 가능하다. 중복 CAS의 여러 화학물질 ID는 후보 목록에 보존하고 파일럿 우선, 동일 그룹에서는 ID 문자열 오름차순으로 대표 ID를 선택한다. 신원 충돌은 별도 표시하며 화학적 동일성 확정은 아니다. 같은 ID가 서로 다른 CAS에 해당하면 제외한다. 물질명 검색 표본은 전체 산업화학물질의 확률표본이 아니며 실제 산업용도나 단일성분 여부를 보장하지 않는다.

### 실행 (기존 저장소 루트, PowerShell)
```powershell
git switch main
git pull --ff-only
python -m unittest discover -s research/kosha_msds -p "test_*.py"
python research/kosha_msds/expand500.py discover --max-calls 200
python research/kosha_msds/expand500.py collect --max-calls 1500
```

기존 .env의 KOSHA_MSDS_SERVICE_KEY를 사용한다. 키 변경 불필요. 목록 후보가 부족하면 discovery_audit.csv를 확인하고 --keyword 검색어 를 추가하거나 --pages-per-keyword 5 로 재실행한다. 500 미만이면 기본적으로 목록을 확정하지 않는다. 명시적으로 --allow-shortfall을 지정할 때만 더 작은 집단을 확정한다. 오류 또는 호출량 제한으로 검색이 불완전하면 목록을 확정하지 않고 중단한다. 검색 페이지 캐시를 재사용한다. selection.json이 만들어지면 그 run의 목록은 고정되므로 이후 다른 선정 조건은 새 --run 사용.

API 공식 안내의 개발계정 제공량은 2,000건이며 실제 계정 잔여량은 사용자가 확인해야 한다. 500종 x 6항목 = 상세 3,000건이며 목록조회/재시도는 별도이다. 위 200 및 1,500은 프로세스별 요청 상한이지 일일 누적 상한이 아니다. 다른 API 사용량도 고려한다. 기존 pilot_v01에서 CAS/ID/항목/원문 SHA가 일치하는 정상 v0.2 상세 XML 및 메타데이터는 복사하여 요청량을 줄인다. 독성정보(11번)를 500종 전체에서 우선 확보하고 2,15,1,3,16번 순서로 진행한다. 자료없음 문구는 API 오류와 다르며 독성 음성으로 분류하지 않는다. HTTP 정상이나 빈 항목은 empty로 별도 집계한다.

collection_progress.json에서 pending_or_error가 0이 아니면 오류와 잔여 한도를 확인하고, 한도가 초기화되거나 승인된 잔여량이 충분한 때 아래 명령을 동일 run으로 다시 실행한다. 캐시된 정상 응답은 새 호출 없이 읽는다. 기존 자료는 삭제하지 않는다. quota/auth 코드 20/22/23/29/30/31 및 반복 오류에서 중지한다.

```powershell
python research/kosha_msds/expand500.py collect --max-calls 1500
python research/kosha_msds/structures.py --run expanded_500_v03
```

구조 수집은 PubChem 별도 API를 사용한다. 구조 후보는 CAS 동의어·신원 검토 전 확정 구조가 아니다. 완료 후 outputs/kosha_msds/expanded_500_v03 폴더만 ZIP으로 공유한다(.env 제외). 수집 목록 및 진척은 selection.json, discovery_candidates.csv, discovery_audit.csv, collection_progress.json, collection_audit.csv, summary.json에서 확인한다. 전체 원문/독성 추출/구조 후보/evidence_review.csv도 포함한다. 사람·동물 라벨은 전부 수동 검토 전까지 미확정이다. 이번 버전은 수집 확대이며 500종 실제 조회 결과와 단위 테스트 실행은 로컬에서 확인해야 한다.


## v0.2 수집 오류 수정 (2026-11-29)

실제 pilot_v01 업로드 감사: CAS 56/56, 구조 후보 56/56, 상세 요청 336건 중 HTTP 400 280건, HTTP 정상 56건도 11번이 아니라 1번 정보였다. 448개 원문 행 모두 A 코드. 원인은 기존 endpoint 번호 계산 및 XML 필드 매핑 오류. 공식 명세에 따라 1번 getChemDetail011, 11번 getChemDetail111, 15번 getChemDetail151 등으로 수정했다. 실제 응답의 msdsItemNameKor, itemDetail, upMsdsItemCode 매핑을 추가하고 섹션 코드 접두사 검사를 적용했다. 기존 raw/detail은 보존하지만 더 이상 읽지 않고 새 raw/detail_v02를 사용한다. 기존 raw/list와 raw/pubchem은 그대로 재사용할 수 있다.

```powershell
git switch main
git pull --ff-only
python -m unittest discover -s research/kosha_msds -p "test_*.py"
python research/kosha_msds/collect.py collect --run smoke_v02 --search 71-43-2 --condition 1 --limit 1 --max-calls 12
```

smoke_v02의 collection_audit.csv에서 각 섹션 성공 여부, stot_re_candidates.csv에서 실제 11번 반복노출 문구를 확인하고 진행:

```powershell
python research/kosha_msds/collect.py collect --run pilot_v01 --max-calls 450
```

기존 pilot_v01에서 성공한 목록과 PubChem 후보는 재수집할 필요 없다. 이전 결과 CSV와 summary는 재생성되며 수동 evidence_review.csv는 보존한다. 이번 최초 파일럿은 수동 검토가 모두 pending인 상태였다. 신규 API 응답 검증은 로컬 재실행 필요. 11번의 실제 자료 확보율이나 인체 반복노출 근거율은 아직 판단할 수 없다. 섹션 코드 관례(A=1, K=11 등)와 새 XML 응답은 smoke에서 확인할 것.


## 연구 방향 (2026-11-29)
기존 혈액독성 A323/B101과 독립적으로 한국 안전보건공단(KOSHA)의 단일 물질 MSDS를 수집한다. 반복노출 특정표적장기 독성(STOT-RE)을 대상으로, 정보가 부족한 신규 대체 후보에 어떤 표적장기 평가가 필요한지 제안하는 사전 평가체계를 개발한다. STOT-RE는 장기 반복노출 유해성 분류이며, 인체 관찰 결과와 동물시험에 근거한 인체 유해성 추정은 다르다. 발암성, 생식독성, 급성독성은 이번 핵심 범위에서 제외한다. 만성독성의 강도, 실제 건강위험, 안전한 대체 여부를 확정하지 않는다.

기존 연구 파일은 변경하지 않는다. 이 단계는 수집 및 근거 검토 기반을 만드는 v0.1이며 모델 학습 결과는 아직 없다.

## 1. 설치 및 실행 (Windows PowerShell)
저장소를 이미 내려받았다면 기존 로컬 .env를 삭제하거나 덮어쓰지 말 것. 작업 중인 파일이 있다면 먼저 별도 보존한다.

```powershell
git fetch origin
git switch main
git pull --ff-only
python -m pip install -r research/kosha_msds/requirements.txt
python -m unittest discover -s research/kosha_msds -p "test_*.py"
```

기존 연구 파일은 그대로 유지한다. 인증키 값은 공유하지 않는다.

루트 .env의 KOSHA_MSDS_SERVICE_KEY를 최우선 사용한다. 기존 키도 자동 탐색: KOSHA_MSDS_API_KEY, KOSHA_API_KEY, MSDS_API_KEY, KOSHA_SERVICE_KEY, MSDS_SERVICE_KEY, DATA_GO_KR_API_KEY, DATA_GO_KR_SERVICE_KEY, PUBLIC_DATA_API_KEY, SERVICE_KEY. 다른 변수명이라면 --key-var 실제_변수명 을 전달한다(값이 아닌 변수명). 키는 출력/커밋하지 않는다. 기존 .gitignore는 .env 및 outputs/를 제외한다. 공공데이터포털에서 새 API 서비스(15157612) 활용 승인 여부를 확인한다. 기본 URL은 2026년 공개 문서의 https://apis.data.go.kr/B552468/msdschem1 이며, 구 서비스에 유효한 키라면 .env에 KOSHA_MSDS_BASE_URL=https://apis.data.go.kr/B552468/msdschem 설정 가능. 구 서비스 작동 여부는 현지 확인 필요.

### 첫 호출: 벤젠 1종
```powershell
python research/kosha_msds/collect.py collect --run smoke --search 71-43-2 --condition 1 --limit 1 --max-calls 12
```

outputs/kosha_msds/smoke/summary.json, search_audit.csv, collection_audit.csv, section_coverage.csv를 확인한다. 목록 매칭, 11번 응답, item_name/item_value가 정상인지 실제 XML과 대조한다. 응답 필드가 예상과 다르면 raw XML은 보존되므로 매핑을 조정할 수 있다. 빈 값/오류를 독성 음성으로 처리하지 않는다.

### 파일럿: 선정 용제 56종
```powershell
python research/kosha_msds/collect.py collect --run pilot_v01 --max-calls 450
python research/kosha_msds/structures.py --run pilot_v01
```

56종은 조사 편의상 선택한 여러 용제군의 초기 표본이며 전체 한국 산업화학물질을 대표하지 않는다. 혼합 이성질체도 자료 품질 조사에는 포함하되 단일 분자 모델에는 자동 편입하지 않는다. 기본 수집: MSDS 1(용도), 2(분류), 3(성분), 11(독성), 15(규제), 16(출처·개정). 키 사용량은 승인 한도에 맞춰 --max-calls를 낮춘다. 동일한 run 이름과 검색 옵션으로 다시 실행하면 성공한 원문을 재사용한다. 서로 다른 검색 조건, 갱신 시점 또는 새 데이터셋은 다른 run 이름 사용.

### 확대: 독립 CAS 목록 또는 검색어
```powershell
python research/kosha_msds/collect.py collect --run expanded_v01 --seed my_cas_list.csv --limit 1000 --max-calls 1000
python research/kosha_msds/collect.py collect --run keyword_v01 --search 에테르 --condition 0 --limit 100 --max-calls 700
```

CAS CSV 첫 행은 CAS 열을 포함해야 한다. 검색 결과가 여러 물질이면 각각 보존하며 CAS 조회는 정확 일치만 수집한다. 공공 API가 전체 목록 조회(빈 검색어)를 지원하는지 실측 전에는 전체 모수라고 주장하지 않는다. 확대 대상 선정 규칙 및 제외 사유를 별도 기록한다. --sections 1 2 3 8 9 11 15 16 으로 노출기준/물성 추가 수집 가능. 캐시 재가공은 키 없이:
```powershell
python research/kosha_msds/collect.py build --run pilot_v01
```

## 2. 산출물
- inventory.csv: 검색 결과의 화학물질 ID, CAS, 명칭, 목록 갱신정보(있을 경우).
- search_audit.csv / collection_audit.csv: 조회 성공, 누락, 오류 및 호출 결과.
- raw/: 응답 XML 및 수집일/원문 해시, PubChem 후보 원문. API 키는 저장하지 않는다.
- msds_items.csv: 모든 원문 항목, 코드, 부모코드, 원문 위치 및 해시. 모든 섹션을 보존한다.
- stot_re_candidates.csv: 2·11번 반복노출/H372/H373 관련 후보 문구. 단순 키워드 추출이며 확정 라벨이 아니다.
- section_coverage.csv / summary.json: 실제 수집 품질 확인. 11번 존재와 독성 근거 존재는 다르다.
- evidence_review.csv: 표적장기별 human, animal 각각 U(초기 미검토), 수동 판독 근거, 출처 및 검토상태. 수동 검토 파일은 재실행으로 덮어쓰지 않는다.
- structure_candidates.csv: CAS로 조회한 PubChem CID/SMILES/InChIKey 후보와 정확 CAS 동의어 여부. 동의어는 신원 확인의 단서일 뿐 독립적인 신원 확증은 아니다.

## 3. 판독 규칙 (초안)
평가 단위는 CAS 및 표적장기(혈액, 신경계, 간, 신장, 호흡기, 기타). 기타 장기는 notes에 명시. 인체 및 동물 근거 각각 P(유해효과 근거), N(충분한 시험조건에서 조건부 미관찰), U(불충분/미확인), C(상충)로 구분한다. review_status는 pending/accepted/hold로 관리하고 accepted에만 학습 사용. 11번 원문에서 동일 근거 단위의 대상종·반복 노출·표적장기·효과가 일치하는지 확인한다. 인체 언급만으로 P가 되지 않으며 MSDS 2번의 H372/H373만으로 인체 P를 부여하지 않는다. 분류되지 않음, 자료없음, API 오류는 N이 아니다. 각 근거의 source_row_id와 근거 원문, 출처를 남긴다. 반복노출 자료에 없는 노출경로나 기간은 빈 값으로 둔다. 상충 근거와 복수 연구는 근거별로 보존하고 수동 adjudication 후 요약한다. 원문 출처에서 확인되지 않는 정보는 추정하지 않는다. 동일 CAS 여러 레코드, 혼합물·염·무기물·고분자 및 신원 충돌은 검토 보류한다. 모델 입력용 단일 분자 승인 및 독성 검토가 완료되기 전에는 학습하지 않는다.

## 4. 후속 평가체계 설계 (미구현)
- 독성 근거 은닉: 평가물질의 근거 전체 또는 표적장기별 근거를 숨기고, 구조 유사체·독성 근거 기반 우선평가 항목을 제안한다. 은닉된 라벨이나 문구, 2/15번 분류와 법규가 정답의 대리변수로 학습되지 않도록 제외한다.
- 구조군 분리, 중복 CAS/구조 및 공통 원시험 출처 점검; 모델 튜닝과 최종 평가 분리.
- baseline: 전체 장기 평가, 빈도 기반, 최근접 유사체. 제안 모델의 우선평가 항목 포괄율 및 고정된 평가 예산에서 누락률/업무량 비교.
- P와 확인된 N만 성능 평가에 사용. U는 음성이 아니며 자료 미확인율 별도 제시. 인간/동물 근거 결과는 별도 보고. 확보된 인체 P/N 표본수에 따라 연구 범위를 확정한다.
- 과거 공개 시점 검증은 역사적 MSDS 또는 최초 공개 독성근거가 확보되었을 때만 진행. MSDS 작성일/개정일은 최초 독성 발견일이 아님.
- 대체 사례는 동일 용도 확인 후 적용. 구조 유사성으로 대체 가능성/안전성을 단정하지 않는다. 국내 법적 관리정보는 후속 조치 검토용이며 모델의 독성 입력값으로 사용하지 않는다. MSDS 15번은 현행 법령 원문과 별도로 대조해야 한다.

## 5. 출처와 상태
- 공공데이터포털 KOSHA API: https://www.data.go.kr/data/15157612/openapi.do
- KOSHA 화학물질 정보: https://msds.kosha.or.kr/MSDSInfo/
- PubChem PUG REST: https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest
- KOSHA MSDS는 작성·검토 지원 참고자료이며 법정 제조사 MSDS나 원저 독성시험을 대체하지 않는다.
- 실제 인증키를 사용하는 live smoke test, 실제 응답 구조, 인체 근거율, 단위 테스트 실행은 로컬에서 확인 필요. 포함된 테스트는 모의 XML 기반이다. 현재 수집된 실데이터나 확정 독성 라벨은 없다.
