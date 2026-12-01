# KM-RET v1.7 — ECHA Annex VI 양성 후보 추가 실험

## 목적
v1.6에서 사전 설정한 내부검증 기준 Morgan-SVM PN을 선정하였고 PNU25는 반도체 탐색평가에서 더 높은 AUC를 보였지만 우월성 미확정. 이번에는 모델 알고리즘을 고정하고 EU 양성 후보 추가 효과만 확인한다. 추가 알고리즘이나 하이퍼파라미터 탐색 없음. 네 건강유해성에 같은 알고리즘과 데이터 구성 사용. 기존 학습·평가 결과의 덮어쓰기 금지.

## 원본 및 분류
사용자가 제출한 annex_vi_clp_table_atp23_en.xlsx의 SHA256: 2a273b00c0bb97c58989964cfce1a622e5a6129fd04e5455e050a8939b6fce8f. 연구 기준일 2026-12-01 고정. ATP23 4441행, History 6281행. 미래 적용 항목 32건 중 10건은 Index No의 과거 적용 분류를 복원, 22건 제외, 4419행. 이미 삭제된 index는 되살리지 않음. 공식 법적 근거는 EUR-Lex이며 엑셀은 비공식 정보용 정리본이다. 원본·파생 자료·캐시·모델은 공개 저장소에 올리지 않는다. data/private/ 및 outputs/는 기존 .gitignore 적용. 
Classification Hazard Statement Code(s)의 H350/H350i/H351, H340/H341, H360/H361 및 세부 코드, H372/H373만 추출. 분류 class 일치 검사. H362 수유 영향은 현재 정의에서 제외. H-code 부재는 N도 신규 학습 U도 아니다. 유효 단일 CAS 체크섬, 복수 active index, Notes가 있는 항목(조건부 조성 등), 복합물질 의심명, class mismatch는 보류. 유해성별 source row, index, CELEX, 적용일, H-code, Notes와 SCL 등을 로컬 감사표에 남긴다. 기존 후보와 EU P의 CAS/endpoint 불일치는 existing_N_conflicts.csv와 panel_N_conflicts.csv에 기록하되 기존 라벨 및 평가집합은 변경하지 않는다. 이 때문에 기존 라벨의 품질 문제는 여전히 남는다. 별도 근거 검토 후 데이터 품질 개선 실험 필요.

## 구조 수집 및 공통 코호트
공식 PubChem PUG REST 사용(https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest). CAS name lookup 한 CID 및 exact CAS synonym 확인, stereo SMILES와 InChIKey 수집. PubChem synonym은 검증된 CAS 등록부가 아니므로 후보 identity에 불과하다. RDKit InChIKey 일치, 단일 연결 성분, 탄소 포함, canonical isomeric SMILES, connectivity, uncharged tautomer, Morgan fingerprint 검사. 복수 CID, identity 불일치, 구조 부재, 복합 구조 보류. 원래 v0.7 입력 5개 파일의 해시와 전체 CAS(구조 미확보 포함), v1.3 pool/representation 그룹, v1.5 retained/purged와 249개 반도체 CAS 및 알려진 구조를 차단한다. 원래 파일 누락 또는 해시 변경은 오류 처리. 새 구조가 기존 CAS/구조/동일 fingerprint 그룹과 연결되거나 서로 다른 신규 CAS가 같은 그룹이면 제외. 기존 평가집합의 모든 라벨과 구조, 기존 fit 유지. 신규 EU 적격 P만 fit에 추가. 동일 scaffold이나 근접 유사구조까지 제외하는 실험은 아니다. 
원본 파일 및 이전 ZIP의 제한된 CAS 목록으로 독립 사전검사한 결과, 1598 positive CAS 중 보수적 분류 필터 후 기존 목록에 없는 수집 대상 최대 411종(발암성 128, 변이원성 52, 생식독성 152, STOT-RE 255 endpoint 기록). 로컬 전체 원천 CAS와 구조 검토 후 감소 가능. 모든 자동 적격은 provisional; 법적·독성학적 전문가 확인 완료라는 뜻이 아님. 원래 1131 신규 CAS 추정치와 최종 수집/학습 표본은 다르다.

## 네 조건
A baseline PN / B baseline PNU25 / C echa_added PN / D echa_added PNU25. 각각 4 endpoint, 3 seed(42,43,44), 48 model bundles. 고정 Morgan-SVM RBF C=1 gamma=scale, 기존 v1.5 training policy 그대로. PNU25 U는 기존 적격 U만 weak contrast, 분류 미확인≠음성. ECHA는 P-only additions이므로 N 부족 해결 실험은 아님. 모든 일반 validation/development 및 historical semiconductor panel의 참조집합은 동일. 선정은 validation macro ROC-AUC, 동률 AP, 고정 tie-break. 평가 결과로 재선정 금지. 동일 validation 기반 AD .4 / empirical precision .8 / support 10, P/U 출력만. AP, AUC, recall, precision, coverage 등 평가; 단일 클래스 metric 공란, 4개 유해성 모두 있어야 macro. PNU 가중치와 bagging 유지. 예측 점수는 보정된 독성 발생 확률이 아니고, U는 판정 보류이며 안전성을 뜻하지 않는다. 과거 탐색에 쓰인 반도체 패널은 독립 외부검증 아님. 추후 별도 음성 근거 확보 및 독립 검증 필요.

## 실행
기존 chemprop 환경 및 v1.5 성공 run 전체 유지. GPU 불필요. 원본 엑셀 파일을 다운로드한 상태 그대로 다음 위치에 복사: D:\semiconducterqsar\data\private\echa\annex_vi_clp_table_atp23_en.xlsx
PowerShell:
```powershell
cd D:\semiconducterqsar
git switch main
git pull --ff-only
conda activate chemprop
New-Item -ItemType Directory -Force data/private/echa
# 탐색기에서 원본 엑셀을 위 폴더에 복사. 저장/편집하지 말 것.
python -m pip show openpyxl
# openpyxl이 없는 경우에만: python -m pip install openpyxl
python -m py_compile research/kosha_msds/semiconductor_echa.py
python research/kosha_msds/semiconductor_echa.py smoke
python research/kosha_msds/semiconductor_echa.py probe
python research/kosha_msds/semiconductor_echa.py prepare
python research/kosha_msds/semiconductor_echa.py collect
python research/kosha_msds/semiconductor_echa.py audit
```
probe는 acetic acid CAS 64-19-7의 공식 API 응답 점검. collect는 CAS별 로컬 JSON 캐시, 일시적 HTTP 오류 재시도 및 rate 제한; 네트워크 오류 후 동일 collect 재실행으로 완료 CAS 건너뜀. 이미 잠긴 단계는 재실행하지 않음. 오류 또는 TRAIN BLOCKED이면 로그 공유. 원본 위치가 다르면 prepare에 --excel "절대경로" 가능. 다른 v15 run이면 prepare에 --previous-run 지정. 새 run은 모든 단계에 같은 --run semiconductor_echa_v17_retry 등 지정.

audit 후 먼저 제출할 요약 파일 (원본 및 상세 EU 파생 자료 재배포 제한 고려):
```powershell
Compress-Archive -Path "outputs/kosha_msds/semiconductor_echa_v17/prepare_manifest.json","outputs/kosha_msds/semiconductor_echa_v17/collection_manifest.json","outputs/kosha_msds/semiconductor_echa_v17/audit_manifest.json","outputs/kosha_msds/semiconductor_echa_v17/cohort_counts.csv" -DestinationPath "semiconductor_echa_v17_audit.zip" -Force
```
audit 결과를 검토하고 provisional 후보를 수용하기로 한 경우에만:
```powershell
python research/kosha_msds/semiconductor_echa.py train --accept-candidates
python research/kosha_msds/semiconductor_echa.py evaluate
Compress-Archive -Path "outputs/kosha_msds/semiconductor_echa_v17/prepare_manifest.json","outputs/kosha_msds/semiconductor_echa_v17/collection_manifest.json","outputs/kosha_msds/semiconductor_echa_v17/audit_manifest.json","outputs/kosha_msds/semiconductor_echa_v17/cohort_counts.csv","outputs/kosha_msds/semiconductor_echa_v17/validation_*.csv","outputs/kosha_msds/semiconductor_echa_v17/selection.json","outputs/kosha_msds/semiconductor_echa_v17/training_manifest.json","outputs/kosha_msds/semiconductor_echa_v17/evaluation_*.csv","outputs/kosha_msds/semiconductor_echa_v17/evaluation_manifest.json","outputs/kosha_msds/semiconductor_echa_v17/selected_semiconductor_triage.csv" -DestinationPath "semiconductor_echa_v17.zip" -Force
```
모델/원본/캐시/개별 EU 분류표는 로컬 보관. 필요하면 로컬에서 개별 감사 검토를 진행. 이번 구축 시 원본 workbook의 날짜/분류 필터를 별도로 검사했지만 저장소 코드 전체를 실제 사용자 환경에서 실행하지는 못함. API probe 및 smoke에서 검증할 것. 연구 결과/성능 향상 아직 미확정.

## 2026-12-01 audit hotfix 및 기존 수집 캐시 복구
사용자 F:\semiconducterqsar에서 audit가 CAS 134-47-4의 기존 구조 재계산 단계에서 실패. 원래 예외를 숨겼으므로 구체적 RDKit 실패 원인은 미확인. hash-verified v0.7 ledger의 connectivity/tautomer group을 우선 재사용하고 canonical/fingerprint는 검사한다. 엄격 cohort의 필수 구조 키가 누락되면 계속 중단. 기존 scope 외 구조의 tautomer 실패 시 가능한 CAS/canonical/connectivity/fingerprint 키를 유지하고 original_anchor_warnings.csv로 기록. 신규 EU 후보는 기존 전체 구조 검증 규칙 유지. 원래 run을 보존하고 검증된 기존 prepare/collection/cache 해시를 확인하여 새 run에 복제한다. 기존 환경을 바꾸지 않는다.
```powershell
cd F:\semiconducterqsar
git pull --ff-only
python -m py_compile research/kosha_msds/semiconductor_echa.py
python research/kosha_msds/semiconductor_echa.py reuse --run semiconductor_echa_v17_fix
python research/kosha_msds/semiconductor_echa.py audit --run semiconductor_echa_v17_fix
```
reuse는 기존 semiconductor_echa_v17의 정확한 이전 코드 blob(09d89c0ec5ea22daade254d006710d0d416193f5)과 모든 캐시/입력 해시를 검사한다. 수집 API 재호출 없음. 이후 train/evaluate도 반드시 같은 --run semiconductor_echa_v17_fix 사용. ZIP 명령 경로 역시 v17_fix로 변경. 신규 코드의 실제 사용자 환경 실행 아직 미확인. RequestsDependencyWarning은 해당 ValueError 직접 원인이 아니므로 환경 변경 불필요.
