# v2.1 — NIST 공식 반도체 사용물질 한정 혈액독성 평가

## 연구 결정
사용자는 일반 산업화학물질이 아닌 반도체 제조관련성의 출처가 확인된 물질만 적용대상으로 사용하기를 원한다. NIST-CPO/EA-001, 2024-06-28, Appendix D Table D-1 (PDF p177–188, printed D-2–D-13)를 우선 모집단으로 설정한다. 대표적 과거/현재 사용 목록이며 전수, 현행 사업장, 실제 노출의 증거는 아님. 원문 https://www.nist.gov/system/files/documents/2024/06/28/Final%20PEA%20for%20Modernization%20and%20Expansion%20of%20Semiconductor%20Fabs%206-28-2024%20-%20OGC-508C.pdf
사용자 첨부에서 추출한 NIST_2024_semiconductor_185_source_audit.csv: 185 distinct CAS; PDF 표에서 직접 추출한 CAS+PDF page 185개와 완전일치 확인. SHA256 cdb26503a1e024add35812e5a8e56a8b709d8d18d268fa69421041b9e33242a9. 기존 249종과 98 중복(45 ledger_structure_match, 53 hold), 87 신규. 기존 249와 합집합 336을 사용하지 않는다. NIST 이외 기존 151종과 확장 903종은 원문 증명 전 보류. NIST 명단의 이름·용도는 그대로 유지, CAS 120-92-3 원문 alternate Cyclopentane vs Cyclopentanone 충돌 hold. 무기물/복합물/고분자 범위 밖은 별도 기록, 무독성으로 간주 금지.

## 실험 설계
최종 목표는 기존 v2.0과 동일한 혈액/조혈계 STOT-RE 후보 분류. 일반 KOSHA/NITE/ECHA 자료는 학습 자료로 유지. v2.0의 M0 SVM이 일반 및 역사적 반도체 평가에서 가장 높은 AUC를 보였으나, M4가 내부검증 선정 모델이었다. v2.1은 모델 알고리즘 개선과 대상집합 변경을 혼동하지 않도록 고정 M0만 먼저 재학습하는 기준선. 현재 NIST 모집단에서 성능 비교 후 알고리즘을 선택하는 것은 금지. 보조학습 및 혈액학적 시험 라벨 확대는 별도 후속 실험. P/N 참조는 기존 v2.0의 정확히 연결된 기본/동결 혈액 라벨만, 없는 자료는 U(음성 아님). 기존 NITE 라벨의 범위 확대/새 시험 데이터 수집 없음. 따라서 신규 87종 중 P/N 전부를 회수한다는 보장 없음.

## 감사와 누출 차단
v2.0 freeze, review 및 v1.7 원본 잠금 검증. 기존 v0.7 ledger/raw/test/pool, 원본 구조 앵커, EU 구조감사/추가자료, v2.0 component를 함께 연결. 모든 185 CAS 및 기존 249 CAS의 component를 기존 fit/validation/general에서 제외(과거 제외를 해제하지 않음). canonical SMILES, connectivity, 가능한 tautomer, fingerprint 키로 전이 중복 차단. 해결되지 않은 구조 앵커의 완전한 분자 중복 부재는 보장 불가하며 anchor_warnings.csv 유지. 여러 구조 후보/정규화 오류/원문 복합물/이전 scope hold는 보류. 단일성분 탄소 포함 분자는 후보만 생성하며, 무기탄소 화합물, 금속착물, 반복단위 등 실제 모델 적용 범위와 명칭/등록정보는 수동 검토. --resolve-missing은 기존 구조가 없는 CAS에 한정하여 PubChem 정확 CAS synonym 및 InChIKey 조회(독성자료 수집 아님, 네트워크 필요). 기본 감사는 오프라인 기존 구조만 사용. 최종 승인 기록은 identity_review.csv APPROVE + review_note 필수, 빈값/HOLD 제외. P/N 충돌 component U, 참조는 component 대표 1개. 모든 NIST 물질을 선별 결과와 관계없이 훈련에서 차단. 과거 연구에서 사용된 물질이므로 전향적 독립 외부검증으로 주장하지 않는다.

## Windows 단계 1 — 기존 CSV 다운로드 및 감사
CSV를 D:\semiconducterqsar\NIST_2024_semiconductor_185_source_audit.csv 에 원본 그대로 저장(Excel에서 재저장 금지, SHA 고정).
```powershell
cd D:\semiconducterqsar
git pull --ff-only
conda activate chemprop
python -m py_compile research/kosha_msds/semiconductor_nist_v21.py
python research/kosha_msds/semiconductor_nist_v21.py smoke
python research/kosha_msds/semiconductor_nist_v21.py audit
$dir = "outputs/kosha_msds/semiconductor_nist_v21"
Compress-Archive -Path "$dir/audit_manifest.json","$dir/nist_source_audit.csv","$dir/identity_review.csv","$dir/audit_counts.csv","$dir/retained_primary.csv","$dir/excluded_primary.csv","$dir/registry_lookup.csv","$dir/anchor_warnings.csv" -DestinationPath "semiconductor_nist_v21_audit.zip" -Force
```
감사 ZIP 먼저 검토. 구조 부족시 선택적으로 새 run의 audit --resolve-missing --run semiconductor_nist_v21_registry 실행. 동일 run 덮어쓰기 금지. run 이름 일관되게 사용. 수동 review 이후에만 freeze 실행. 승인 기준은 산업 사용 출처, CAS/원문 명칭/등록 구조 일치와 모델 구조범위. 참고 독성 라벨에 따라 승인 여부를 선택하지 않음.
```powershell
python research/kosha_msds/semiconductor_nist_v21.py freeze
python research/kosha_msds/semiconductor_nist_v21.py run
$dir = "outputs/kosha_msds/semiconductor_nist_v21"
Compress-Archive -Path "$dir/*manifest.json","$dir/*counts.csv","$dir/nist_target.csv","$dir/evaluation_*.csv" -DestinationPath "semiconductor_nist_v21.zip" -Force
```
fit P/N 각5, validation 각2 미만 차단(실행 최소 조건, 통계 신뢰성 기준 아님). NIST P/N 모두 존재할 때만 AUC/AP, U는 점수만. validation AD .4, precision .8, support 10 고정; 조건 부족하면 보류, 완화 금지. SVC C=1 RBF balanced Morgan2048. 학습·검증·일반평가 코호트 감소 기록. 원문 및 CSV의 CAS/page 대조 확인 완료. Python 코드 저장 완료, 사용자 로컬 전체 실행 및 구조/라벨 counts는 미검증. 기존 v2.0/v1.7 코드는 변경하지 않음.
