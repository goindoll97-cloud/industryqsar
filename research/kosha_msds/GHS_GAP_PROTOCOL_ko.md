# KM-RET v0.4 — 국내 GHS 유해성 정보 공백 탐지 연구

## 목표
한국 안전보건공단(KOSHA) MSDS의 2번 분류를 대상으로, 분자구조 기반 장기 건강 유해성 분류 우선검토 체계를 개발할 수 있는지 검토한다. 국내 자료에 누락된 분류와 해외 평가 결과의 차이를 외부 검증 대상으로 삼는다. 기업의 의도적 규제회피, 반도체 근로자의 질병 원인, 비공개 성분의 정체는 추정하지 않는다. 구조가 확인된 물질의 검토 우선순위를 제안하는 연구이다.

## 현재 단계: 데이터 수집 및 분류 감사
이전 500종 조사에서 확보한 discovery_candidates.csv의 고유 CAS 전체를 수집 대상으로 고정한다. 실제 업로드의 5,885행 중 유효 고유 CAS 4,195종 확인. 이는 40개 검색어와 제한된 페이지 범위의 후보집합이지 KOSHA 전체 모집단이 아니다. 기존 500종 선택 ID를 우선 유지한다. 추가 후보에서 복수 ID 또는 ID-CAS 충돌을 기록하고 자동 양성 편입을 제한한다. 기존 A323/B101 혈액독성 데이터는 사용하지 않는다.

수집 순서: 2번 전체, 화학구조, 11번 근거 확인, 필요시 1/3/15/16번. 2번 B02 분류와 B0406 유해문구를 독립 추출하여 대조한다. 발암성(H350/H351), 생식세포변이원성(H340/H341), 생식독성(H360/H361 및 접미사), STOT-RE(H372/H373). 수유독성 H362 및 STOT-SE는 이번 범위 제외. 구분 1A/1B는 원문 보존. category와 H 코드가 일치한 P는 관찰된 분류의 잠정 라벨이지 원저 검증 완료나 인체 독성 확정이 아니다. 분류 미기재, 자료없음, API 미수집, 불일치, 명시적 비분류는 모두 U로 보존하되 서로 다른 status로 구분한다. 음성 N은 적절한 분류평가 근거를 검토한 후 label_review.csv에 별도로 기입한다. CMR 또는 STOT-RE의 다른 항목 양성은 해당 항목의 음성을 의미하지 않는다.

## 실행 (Windows PowerShell, 저장소 루트)
```powershell
git switch main
git pull --ff-only
python -m pip install -r research/kosha_msds/requirements.txt
python -m unittest discover -s research/kosha_msds -p "test_*.py"
python research/kosha_msds/ghs_gap.py prepare
python research/kosha_msds/ghs_gap.py collect --max-calls 1500
```
기존 outputs/kosha_msds/expanded_500_v03 폴더가 필요하다. 기존 .env의 KOSHA_MSDS_SERVICE_KEY 유지. prepare는 목록 및 원문 해시를 확인하고 기존 원문을 복사하며 원본 run은 변경하지 않는다. API 호출 없이 실행 가능. ghs_gap_v04의 고정 목록이 생성된다. 성공 응답은 캐시한다. 500종 정상 응답을 재사용하면 새 2번 호출 목표는 3,695건(재시도 별도). max-calls는 실행별 상한이며 일일 잔여 한도에 맞춰 조절한다. 한도 초기화 후 같은 collect 명령을 반복한다. ghs_progress.json 및 ghs_summary.json 확인. 실패/미수집을 음성으로 처리하지 않는다. 캐시 오류 시 원문 및 메타데이터를 확인한다. 구조는 별도 PubChem API 이용:
```powershell
python research/kosha_msds/structures.py --run ghs_gap_v04
```
필요한 경우 별도 근거 수집(전체 목록에 대해 호출하므로 한도 주의):
```powershell
python research/kosha_msds/ghs_gap.py collect --sections 11 --max-calls 1500
```
2번 집계만 키 없이 재생성:
```powershell
python research/kosha_msds/ghs_gap.py build
```
산출물은 outputs/kosha_msds/ghs_gap_v04. selection.json, inventory.csv, identity_audit.csv, ghs_raw.csv, ghs_labels.csv, label_review.csv, ghs_summary.json, ghs_progress.json, ghs_collection_audit.csv, 구조후보 및 raw 원문. .env는 공유 금지.

## 해외 검증 자료 설계
NITE GHS 및 EU CLP 조화분류 등 원본을 별도 확보하고 CAS, endpoint, category, jurisdiction, source_url, source_version, review_status(accepted/pending)를 정규화한다. foreign_classifications_template.csv는 빈 서식이며 해외 자료 수집/변환이 아직 구현되지 않았다. accepted만 비교하며 양성 분류만 지원하는 초기 감사이다.
```powershell
python research/kosha_msds/ghs_gap.py external --foreign path/to/foreign_reviewed.csv
```
foreign_comparison.csv와 external_holdout_cas.csv 생성. 국내 후보목록 밖이라는 사실은 KOSHA 미등재를 의미하지 않는다. KOSHA 전체 정확 CAS 조회 및 상태 확인 후 Test A(미등재), B(해당 분류 미기재), C(분류 차이)를 확정해야 한다. 동일 CAS뿐 아니라 동일 구조, 염/이성질체, 중복 원자료와 평가 시점 및 GHS 적용 차이를 점검한다. 외부 검증집합 확정 후 모든 학습/튜닝 과정에서 제외한다. 해외 평가가 절대적 독성 정답은 아니다.

## 후속 모델 개발 (미구현)
구조 신원 검토 및 분류 감사 후 독성 항목별 P/N/U 표본수를 확정한다. A: 구조 식별 가능한 전체 유기물; B: 확인된 산업용 유기물; C: 공개 반도체 사용 근거 및 독성학적으로 관련된 구조군. 모든 모델은 동일한 외부 검증집합에서 비교하고 학습 규모 통제, 구조군 분리, 적용범위를 평가한다. N 부족 시 positive-only/PU ranking을 검토하고 양성만 있는 외부집합에서는 recall@k만 보고한다(정확도/특이도/정밀도 산출 불가). 독립적 음성 및 대표성 있는 평가집합 확보 후 PR-AUC 등 평가. 확률 보정 없이는 점수를 독성 확률로 해석하지 않는다. 설명 가능한 부분구조 및 근거를 제시한다. 기업비밀 성분의 구조 미상 시 모델 적용 불가. 실제 산업 사용 여부와 노출, 법규 적용은 별도 검토한다.

현재는 수집 및 분류 감사 코드이며 학습 모델, 해외 원자료 자동 수집, 전체 공단 목록 열거, 실제 API 실행 및 신규 테스트 실행은 완료되지 않았다.
