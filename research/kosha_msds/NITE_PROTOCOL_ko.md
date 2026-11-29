# KM-RET v0.5 — 일본 정부 GHS 분류자료 수집 및 외부 검증 후보 구축

## 원자료 및 범위
NITE 공식 영어 GHS Classification Results 페이지:
https://www.chem-info.nite.go.jp/chem/english/ghs/ghs_download.html
- 분류 목록: https://www.chem-info.nite.go.jp/chem/english/ghs/files/list_all_e.xlsx
- 분류 근거: https://www.chem-info.nite.go.jp/chem/english/ghs/files/list_all_rationale_e.xlsx

기본 소스는 전 연도 일본 정부 GHS 분류 목록이며, NITE Japan-GHS 통합 최신판과는 별개다. 통합판의 최신 분류와 정오표도 추후 확인한다. 원본 다운로드 경로는 공식 도메인의 XLSX 응답으로 확인했으나 현재 작업 환경에서 바이너리 원본을 열 수 없으므로 실제 헤더 및 파싱은 로컬 실행 결과로 검증해야 한다. 분류 근거 엑셀은 원본 보존만 수행하며 자동 근거 결합은 아직 구현하지 않았다.

## 실행 (Windows PowerShell, 저장소 루트)
```powershell
git switch main
git pull --ff-only
python -m pip install openpyxl charset-normalizer
python -m unittest discover -s research/kosha_msds -p "test_*.py"
python research/kosha_msds/nite_ghs.py download --with-rationale
python research/kosha_msds/nite_ghs.py build
python research/kosha_msds/nite_ghs.py compare
```

NITE 원본은 공개 다운로드이므로 API 키가 필요 없다. 동일 run은 원본 및 SHA-256을 보존하며 다시 다운로드하지 않는다. 새 자료는 다른 --run 이름을 사용한다. download에서 근거 파일 다운로드 실패 시 분류 원본이 정상 저장됐다면 build를 먼저 실행해도 된다. 자동 다운로드 실패 시 위 공식 사이트에서 해당 엑셀을 직접 받아 새 run에서 --classification-file 경로 및 --rationale-file 경로로 import한다.

자동 열 탐색이 실패하거나 선택이 모호하면 임의로 컬럼을 가정하지 않고 중단한다. outputs/kosha_msds/nite_ghs_v05/workbook_layout.json을 확인한다. 수동 매핑은 실제 시트명, 마지막 헤더 행, 1부터 시작하는 열 번호를 JSON에 명시한다. 예시는 실제 NITE 열 순서가 아니라 사용법 예시:
```json
{"sheet":"Sheet1","header_row":2,"columns":{"CAS":1,"name":3,"substance_id":4,"year":5,"carcinogenicity":15,"mutagenicity":14,"reproductive":16,"stot_re":18}}
```
```powershell
python research/kosha_msds/nite_ghs.py build --layout mapping.json
```

## 데이터 판정
발암성, 생식세포변이원성, 생식독성, 반복노출 특정표적장기독성만 추출한다. Category 1/1A/1B/2 중 유효 구분은 P_candidate, 명시적 Not classified는 N_candidate, Classification not possible/Not applicable/결측/복수 구분은 U이다. N_candidate는 확인된 음성이 아니다. 모든 후보의 nite_review.csv는 pending으로 초기화된다. CAS 다중값 또는 부가 주석은 물질 신원 검토 대상으로 보류한다. 원문, 시트/행/열, 출처, 해시, 분류연도 보존. 동일 CAS/endpoint의 비어있지 않은 분류 중 명시된 가장 최근 회계연도를 후보로 선택하며 연도가 없거나 충돌하는 경우 검토한다. 이는 공식 통합판을 재현한 결과가 아니며 부분 재분류와 정오표 및 신원 확인 후 확정한다.

## 국내외 비교
기존 outputs/kosha_msds/ghs_gap_v04/inventory.csv 및 ghs_labels.csv 활용. 국내 자료 수집 완료 이전에도 비교 가능하지만 not_collected는 분류 미기재와 구별한다. 국내 후보 목록 밖은 정확 CAS 조회가 필요한 집단이며 KOSHA 미등재 확정이 아니다. 일본 분류가 국내 분류와 다르더라도 오류나 실제 건강위험의 확정이 아니다. 외부 검증 후보 CAS는 별도 기록한다. 최종 학습 전에 검증 대상의 동일 CAS 및 동일 구조, 염/입체화학, 출처 공유, 평가 시점의 중복을 확인하고 제외해야 한다. 자동 구조 기반 분리, 실제 모델 학습, 최종 외부 검증은 미구현. NITE 라벨을 자동으로 국내 학습자료에 합치지 않는다.

## 선택: 구조 수집 (분류 수집 및 검토 이후)
```powershell
python research/kosha_msds/nite_ghs.py reuse-structures
python research/kosha_msds/structures.py --run nite_ghs_v05
```
기존 국내 PubChem JSON 캐시를 동일 CAS로 복사한다. 나머지는 PubChem API를 이용해 조회한다. 기존 구조 후보의 신원 확인은 별도 필요하다. 시간이 오래 걸릴 수 있어 분류 결과를 먼저 확인하는 것을 권장한다.

## 산출물
outputs/kosha_msds/nite_ghs_v05/ 전체를 ZIP으로 공유한다(.env 제외).
- raw/classification.xlsx, raw/rationale.xlsx 및 JSON 원본 메타데이터
- workbook_layout.json, selected_layout.json
- nite_history.csv, nite_labels.csv, nite_excluded_rows.csv, nite_review.csv
- nite_summary.json, inventory.csv
- nite_kosha_comparison.csv, comparison_summary.json, external_candidate_holdout_cas.csv
- 선택: raw/pubchem 및 structure_candidates.csv

현재 코드는 공개자료 수집 및 분류 후보 감사용이다. 실제 원본 파싱 및 테스트 실행은 로컬 확인 전이며, 최종 라벨이나 검증성능을 제공하지 않는다.
