# v2.2: 세 출처 기반 반도체 혈액독성 참조자료 감사

## 목적/범위
- NIST 2024 Table D-1 185 CAS만 산업 적용 대상. 기존 249종 중 NIST 외 물질/일반 산업 후보는 자동 편입하지 않는다.
- NITE STOT-RE 공식 혈액계 분류(Test A), NTP CEBS 혈액학적 실제 시험(Test B)을 분리한다. 기존 NITE 감사의 13P/2N은 역사적 비대시 후보이며 통합 현행 분류·물질 동일성 확인 전 최종 라벨이 아니다. 기존 ECHA/KOSHA는 학습자료 출처로 유지하되 신규 Test A/B의 핵심 출처에 추가하지 않는다. 기존 개별 문헌은 참고 기록, Test B 정답으로 자동 편입하지 않는다.
- NTP DTT Integrated High Value Datasets, DOI 10.22427/NTP-DATA-110-021-001-000-6, Hematology February 2026 (150 MB). 공식 페이지 https://cebs-ext.niehs.nih.gov/cebs/paper/16015 ; 공개 컬럼/설명 https://cebs-ext.niehs.nih.gov/datasets/search/hematol-iad . 제공기관은 전문가 검토 중인 잠정 자료로 명시한다.
- 실제 데이터 파일 URL https://cebs-ext.niehs.nih.gov/cahs/file/download/datasets/Hematology_IAD/202602_Hematology_IAD.xlsx . 메타데이터 URL https://cebs-ext.niehs.nih.gov/cahs/file/download/datasets/Dataset_And_Column_Definitions/DTT_Integrated_Data_Page_Definitions.xlsx . 웹에서 링크와 공개 헤더는 확인했으나 XLSX 다운로드는 도구/네트워크 제한(DNS 실패)으로 실제 원본 파일/헤더 미검증. 로컬에서 inspect 후 audit. 동일 CAS 일치 수 및 시험 수 미확정.

## 실행
기존 두 파일을 저장소 루트 D:\semiconducterqsar 에 원본 그대로 저장:
NIST_2024_semiconductor_185_source_audit.csv, nist_blood_reference_v21_audit.zip.
NIST CSV SHA cdb26503a1e024add35812e5a8e56a8b709d8d18d268fa69421041b9e33242a9; ZIP 내부 nist185_integrated_reference_audit.csv SHA 22c8ee67aab7cbbab6dd741a13f9364ed170a876ba15c8a5928b43a19ff6cf9b; 이전 감사 manifest와도 일치 요구. 원본 파일 재저장 금지.

```powershell
cd D:\semiconducterqsar
git pull --ff-only
conda activate chemprop
New-Item -ItemType Directory -Force data/private/cebs | Out-Null
curl.exe -L --fail --retry 3 "https://cebs-ext.niehs.nih.gov/cahs/file/download/datasets/Hematology_IAD/202602_Hematology_IAD.xlsx" -o "data/private/cebs/202602_Hematology_IAD.xlsx"
python -m py_compile research/kosha_msds/semiconductor_cebs_v22.py
python research/kosha_msds/semiconductor_cebs_v22.py smoke
python research/kosha_msds/semiconductor_cebs_v22.py inspect
python research/kosha_msds/semiconductor_cebs_v22.py audit
$dir = "outputs/kosha_msds/semiconductor_cebs_v22"
Compress-Archive -Path "$dir/*.csv","$dir/audit_manifest.json" -DestinationPath "semiconductor_cebs_v22_audit.zip" -Force
```
openpyxl 설치되어 있어야 함(기존 환경 사용). 다운로드 실패시 공식 페이지에서 동일 2026-02 XLSX 직접 다운로드 후 지정 경로 저장. 원본은 GitHub에 업로드하지 않는다. 다른 파일 또는 schema 변경을 자동 매핑하지 않음; inspect 결과 전달. CSV export도 가능하지만 모집단 전수 감사는 공식 전체 파일을 기본으로 한다. 새 감사는 --out NEW_DIR 사용.

## 감사 출력
- nist185_cebs_reference_audit.csv: 185 CAS 전수, NITE 후보, CEBS 매칭 수, 승인 Test A/B 공란.
- cebs_nist185_raw.csv: CAS 정확 일치 원자료 전수, 모든 원본 열 및 시트/행 번호.
- cebs_descriptive_groups.csv: 동일 study/sex/species/route/dose/unit/duration/assay/vehicle/treatment role 기준 기술통계. 개체 중복/결측/검출한계 부호/불완전 메타데이터는 평균·SD 보류. 시간점 구분과 대조군 매칭 확인 전 추론통계 금지.
- cebs_study_review.csv: 물질-접근번호-시험 ID 기준 잠정 검토표. 누락 ID는 별도 검토; 독립 시험 수로 주장 금지.
- coverage_counts.csv, audit_manifest.json: 모집단 및 원본 행 집계, 해시, 열 정의 기록.
- 원본 다운로드 및 실제 schema/전수 실행 전 코드의 종합 테스트는 미완료. smoke는 합성 데이터용 테스트. 결과 확인 후 다음 단계 코드 확정.

## 참조 승인 및 모델링 후속
1. NITE의 정확 물질 및 통합 분류 확인. NITE 비분류 외 다른 장기 양성/분류불가/미수록은 음성 아님.
2. CEBS 물질 identity/반복투여 기간/실험설계/대조군/측정 시점/용량단위/혈액지표/효과크기/용량반응/독성학적 해석을 검토. 노출 경로 분리. 모든 유의성 단순 합산 금지. 단회시험 제외 또는 별도 보류. 개체별 관찰을 독립 물질 단위로 계산하지 않음. 시험별 무영향은 전체 GHS N이 아님. CEBS 시험에 대해 사전에 정의한 승인 규칙에 따라 P_assay/N_assay/U 분리.
3. NITE 근거와 CEBS 시험 원출처 중복을 식별(시험 제목/ID/보고서/연도/동물종/노출 조건). 중복 시험은 독립 검증이라 부르지 않음. 평가 기준과 승인 라벨은 모델 점수 확인 전 고정.
4. NIST 185 및 모든 기존 반도체 CAS/구조 연결 component를 학습/검증/일반평가에서 제외. v2.1 구조감사/동일성 gate 활용. 기존 v2.1은 v2.0 참조만 연결하므로 새 NITE/CEBS 승인 라벨을 통합하는 후속 스크립트 필요. 기존 잠금 파일 변경 금지.
5. 고정 SVM 기준선 재학습. Test A는 양·음성 모두 있을 때 AUC/AP; Test B는 충분한 시험 단위 음성 참조가 없으면 고정 전체 승인 평가 풀 내 P_assay 회수율@top-k 및 분모 명시. AD와 양성 판정 임계값은 기존 validation 규칙 유지. 소표본 제한 명시.
6. 4번째 출처는 CEBS 실제 CAS 커버리지와 적격 표본 수를 확인한 후 필요할 때만 검토.

### XLSX 우선 자동 탐색 변경 (2026-12-02)
`data/private/cebs` 폴더의 `.xlsx`를 `.csv`보다 먼저 탐색한다. 공식 파일명 우선, 다운로드 변형명 다음, 단일 XLSX 대체 파일명 허용. 모호한 다수 파일은 `--cebs`로 명시. 원본 파일명/해시와 헤더 감사 유지. `smoke`, `inspect`, `audit`를 다시 실행한다. 실제 원본 실행 검증은 아직 필요하다.
