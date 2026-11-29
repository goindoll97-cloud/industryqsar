# KM-RET v0.6 — 독성 분류 근거 및 외부 검증 후보 감사

기존 ghs_gap_v04 및 nite_ghs_v05는 보존한다. 실제 업로드한 NITE v0.5의 분류 시트 및 근거 시트 all_fy_rationale(189,212행, 헤더 포함) 구조를 확인하여 개발했다. 새 산출물은 outputs/kosha_msds/nite_evidence_v06에 기록한다. 원본 분류 및 근거 XLSX와 메타데이터 해시를 검증하고 v0.5 분류 원본 셀을 재대조한다. 동일 CAS, Substance ID, FY, endpoint 및 분류 일치 조건으로 근거를 연결한다. 일치하지 않거나 중복 충돌 시 보류한다. 원문은 보존하며 인체/동물/시험관 관련 표현은 키워드 출현 여부일 뿐 양성 시험 또는 인과관계가 아니다.

## 1. 우선 실행: 근거 결합 및 국내외 비교
```powershell
git switch main
git pull --ff-only
python -m pip install openpyxl charset-normalizer
python -m unittest discover -s research/kosha_msds -p "test_*.py"
python research/kosha_msds/nite_evidence.py build
python research/kosha_msds/nite_evidence.py compare
```
API 호출 없음. 기존 nite_ghs_v05/raw 원본과 nite_labels.csv 및 ghs_gap_v04 자료를 사용한다. NITE 원본을 다시 다운로드하지 않는다. 분류 구분 1 및 2가 함께 명시된 STOT-RE는 각각의 장기 구절이 파싱되고 정확한 분류 근거가 연결된 경우에만 잠정 양성으로 승격한다. 기존 양성도 검토 후보에 불과하다. * 의미는 확인 전 보류한다. v0.5의 최신 비공란 회계연도 선택 자체는 그대로 유지되며 공식 통합 최신판·정오표 검토가 필요하다. 근거 검토표에서 N을 자동 확정하지 않는다. 표적장기 라벨은 분류 구절에서만 추출하며 근거 본문에 등장한 장기를 자동 양성 처리하지 않는다. 혈액/조혈, 신경, 간, 신장, 호흡기, 심혈관, 생식기관, 내분비, 면역, 소화계, 미매핑 등을 태깅한다. 다중 태그 가능.

## 2. 선택: 국내 후보 목록 밖의 정확 CAS 조회
```powershell
python research/kosha_msds/nite_evidence.py lookup --max-calls 500
```
기존 KOSHA 인증키를 사용한다. 국내 GHS 수집과 일일 API 한도를 공유하므로 잔여량에 맞춰 실행한다. 캐시가 저장되어 재실행 시 이어서 처리한다. exact_cas_found는 정확 CAS 일치, zero_results_exact_query는 해당 시점 API 0건 응답, no_exact_match_review는 비일치/불완전 결과, pending_or_error는 미완료이다. 국내 모든 MSDS의 부재를 증명하지 않는다. 이 단계는 등재 검색만 수행하며 새로 찾은 물질의 MSDS 2번 수집은 아직 구현하지 않았다. 기존 국내 학습 모집단을 자동 확대하지 않는다.

## 3. 선택: NITE 구조 수집 및 잠정 중복 검사
```powershell
python research/kosha_msds/nite_evidence.py reuse-structures
python research/kosha_msds/structures.py --run nite_evidence_v06 --max-new 500
```
기존 국내·NITE 캐시를 복사한다. --max-new는 API 호출 횟수가 아닌 신규 CAS 조회 시도 수이다. 필요 시 동일 명령 반복 또는 --max-new 없이 전체 실행. 매 25종 진행률 출력 및 5회 연속 신규 오류 시 나머지 미수집 유지. 정상 캐시는 유지하고 원자적으로 저장한다.
```powershell
python research/kosha_msds/nite_evidence.py audit-structures
```
RDKit 설치 환경 필요. 정확 CAS 동의어, 단일 CID 조회, 단일 연결 탄소 함유 구조를 보수적으로 선택한다. 입체구조 동일 및 입체 구분 없는 canonical SMILES 중복을 확인하고 잠정 학습제외 CAS를 생성한다. 염/tautomer/혼합물/정식 신원 검토와 최종 데이터 분할은 후속 단계이다. 모든 외부 후보를 우선 격리하는 보수적 감사 목록으로 최종 테스트 집합은 아니다. NITE 후보를 학습에 자동 편입하지 않는다.

## 결과 파일
- nite_evidence_labels.csv: 분류, 근거 원문/행/해시, 근거 일치 상태, 키워드 표시
- stot_organ_candidates.csv: 구분별 장기 태그, 원본 구절
- evidence_review.csv: 수동 검토 대장
- evidence_summary.json, evidence_comparison.csv, evidence_comparison_summary.json
- outside_snapshot_cas.csv, candidate_holdout_cas.csv
- 선택: exact_cas_lookup.csv, exact_cas_summary.json, raw/exact_cas
- 선택: structure_candidates.csv, structure_overlap.csv, candidate_train_exclusion_cas.csv, structure_audit_summary.json

우선 1단계 결과 전체를 ZIP으로 공유한다(.env 제외). 이후 표본수 및 근거 품질에 따라 2~3단계를 시행한다. 실제 Windows/API 실행, 최종 독성 라벨 검증, 공유 근거 확인, 모델 학습은 아직 완료되지 않았다.
