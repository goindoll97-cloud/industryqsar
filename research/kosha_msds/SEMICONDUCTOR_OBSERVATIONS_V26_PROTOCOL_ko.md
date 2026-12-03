# v2.6 NITE 반복노출 시험 근거 우선검토 (2026-12-03)

## 자료와 범위
사용자가 제공한 기존 list_all_rationale_e.xlsx SHA256 e57ac6c4b6d8f105f913c6a94827888920f3605c3869b2f9370d30235bb68789. v20 audit의 fit-only base_labels/evidence_candidates 합집합 1,479 CAS, 원본 해당 CAS 모든 hazard 64,970행 중 STOT-RE 1,917행. 기존 blood_observation 258건과 review_blood_N 144건의 합계 402개 evidence ID를 보존함. 신규 외부 출처 없음.

## 우선 검토 규칙
- 실제 시험에서 RBC/Hb/Hct 중 두 가지 이상 감소가 보고된 28~98일 랫드 경구 반복시험: P_obs 후보. 원문 문맥과 실제 시험물질, 기간, 경로, 투여량 확인. 혼합된 종 결과/유사체/염/불명확한 기간/심각한 전신독성 일부 보류. 이는 관찰 결과이며 유해성 확정이나 GHS P가 아님.
- 명시적 혈액학적 무영향/대조군 차이 없음이 보고된 28~98일 랫드 경구시험, 원문 상한 용량 100 mg/kg 이상: N_study 후보. 조건 한정, 물질 전체 음성 아님. ChE 단독/다른 종·경로/저용량 단일시험/다른 혈액학적 변화는 보류.
- 50개 영향 후보 및 15개 무영향 관련 후보(정규식 14 + 별도 검토 1)를 우선 검토. 나머지 258/144 전체를 수작업 판정한 것은 아님. 원시험 보고서를 독립적으로 검증하지 않았음.
- NITE의 GHS 분류는 변경하지 않음. 144개 review_blood_N 모두 신규 공식 N 부여 보류.
- NIST 185 + 역사적 패널249 + 이용 가능한 v15/v20/v24 비학습 CAS/component/canonical/connectivity/Morgan FP 연결에서 사전 제외. 전체 v21 원장으로 최종 누출 검증 필요. 원본 구조 미확보 CAS는 여전히 한계.

## 실제 감사 결과
P_obs 33, N_study 4, 보류28. 사전 구조 검증에서 37개 유지. 기존 주과제 fit181종 중 28종은 추가 시험 근거; 새로운 물질 9종(관찰6, 무영향3). 신규 주과제 P/N=0.
신규 관찰: 119446-68-3,40487-42-1,15875-13-5,156963-66-5,62-23-7,80-09-1.
무영향 4: 71-41-0 row7805,88-18-6 row23050,95-32-9 row28202(기존 공식 N fit),122-40-7 row64961.
v20 최소 보조과제 각 클래스5 기준 미달. 임계값 완화하지 않음. 다중과제 학습/성능 산출 중단. 이후 충분한 음성 근거 확보 후 fold별 클래스/구조 누출 검증 및 동일 코호트 M0/M4 대조 필요. 단일 신규 음성으로 충분하다고 단정하지 않음. 기존 NTP/AI-SHIPS에서 NIST/역사적 패널/검증/일반평가를 모두 제외한 fit-only 시험근거 확장 검토 가능; 원본 시험 및 데이터 코드 검증 후 진행. 동일 시험 중복·GHS 근거 공유 고려. 네 핵심 테스트 출처 유지.

## 제공 파일
semiconductor_observations_v26_audit.zip SHA256 43628432927bc86d456681b3b02a78da68e705a3b1041a135aad9c5a6a30b267.
auxiliary_candidates.csv SHA256 594e3e47724961d147fa17a1e2b8dadcdc2de5f176b1e5a8a276289de062e088.
reviewed_study_candidates.csv SHA256 64d2ca1d15a376ce79d3a6f6207d4c494150a15ea52b59047645e5203980995a.
original_review_queue_402.csv, audit_summary.json, audit_manifest.json, README_ko.txt 포함.
원본 사용자 자료 및 근거 문구는 GitHub에 재배포하지 않음. 이전 모델 코드·동결 자료 변경 없음. v2.6 모델 학습 코드는 신규 구축하지 않았음.
