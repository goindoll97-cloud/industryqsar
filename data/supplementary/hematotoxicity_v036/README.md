# v0.36 — 전체 원본 확보 및 유형 근거 검토 게이트

v0.35까지의 A33/B102 실험 결과는 탐색용으로 유지한다. 전체 A349/B8110/스크리닝2519 원본은 공개 저장소에 없다. v0.27/28 manifest에서 기록한 ZIP 원본을 확보하기 전에는 전체 모델을 실행하지 않는다.

## 사용법 (PowerShell, 저장소 루트)
별도 패키지 설치가 필요 없는 Python 표준 라이브러리 코드이다.
```powershell
python data/supplementary/hematotoxicity_v036/prepare_review.py
```
공개 NITE 인덱스 566건 및 기존 A33종 검토표 생성. 원본을 확보하면:
```powershell
python data/supplementary/hematotoxicity_v036/prepare_review.py --v27 "F:\path\hematotoxicity_v27_supplement.zip" --v28 "F:\path\hematotoxicity_v28.zip"
```
v27만 먼저 제공해도 된다. SHA-256이 기록된 원본과 일치하지 않으면 중단한다. 원본은 압축 해제 없이 필요한 CSV만 읽고 원본 바이트를 로컬 results 하위 private_original_tables에 보존한다. results/는 기존 .gitignore 대상이며 원문 자료를 자동 커밋하지 않는다. 원본 검증은 자료의 독립적인 독성학적 타당성 검증이 아니다.

## 검토 기준
- Type 1/2/3 다중 소속 허용. 자동 표시 0은 음성이 아니다. 566건 원본 인덱스에서 Type1 163, Type2 376, Type3 268 표시.
- Type 3 자동 표시 중 말초 혈구 수 변화, 보상성 조혈, 직접 골수 손상을 구별. 골수 문헌의 기존 M01~M16 근거는 출처 검토 후보로 유지한다.
- 원저 제목, DOI/PMID, URL, 종/노출경로 및 실제 관찰된 효과를 확인한 뒤 검토 열을 채운다. 유형별 배정은 독립적인 원저 확인 후에만 허용.
- 미확인 B를 음성으로 쓰지 않는다. 전체 데이터의 CAS/구조/출처 검증과 학습·검증 연구 중복 감사 후 고정 데이터셋을 사용한다.

## 다음 모델
확인된 유형별 다중 참조 모델을 전체 통합 모델과 동일한 구조군 제외 및 출처 그룹 제외 조건에서 비교한다. 단순히 유형별 최대 Tanimoto를 다시 최대화하는 것은 전체 최대 Tanimoto와 같으므로 신규 모델로 간주하지 않는다. 유형별 학습에 필요한 표본 수와 독립 구조군 수를 먼저 확인한다. 이번 버전은 데이터 준비 단계이며 다중 모델을 학습하지 않는다.
