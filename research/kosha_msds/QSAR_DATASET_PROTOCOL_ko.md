# KM-RET v0.7 — QSAR 후보 데이터셋 및 기초 구조 유사도 평가

현재 연구는 공단 GHS 분류의 정보 공백 탐지이다. 자료에 분류가 없다고 독성 음성으로 처리하지 않으며 기업의 의도, 질환 원인, 법적 적합성을 예측하지 않는다. 최신 업로드 기준 국내 3,443/4,195종 2번 수집, NITE 외부 CAS 1,512종 중 929종 정확 일치, 71종 0건, 512종 대기. 이전 비교 파일의 국내 라벨 해시가 달라 v0.7은 비교 CSV를 그대로 쓰지 않고 양쪽 원자료 라벨을 직접 결합한다.

## 실행
Windows PowerShell, 저장소 루트, 기존 chemprop 환경.
```powershell
git switch main
git pull --ff-only
python -m unittest discover -s research/kosha_msds -p "test_*.py"
python research/kosha_msds/qsar_dataset.py build
```
RDKit, numpy, scikit-learn 필요. 기존 ghs_gap_v04 및 nite_evidence_v06 읽기 전용. API 호출 없음. 실행 시 신규 qsar_dataset_v07 폴더를 생성한다. 우선 build 결과를 확인하고 공유한다. 입력 라벨·구조 파일 SHA256과 RDKit 버전을 고정한다. 국내 원자료를 변경하면 기존 평가 후보를 자동 갱신하지 않으며 --run qsar_dataset_v07b 등 별도 run이 필요하다. 이 단계의 평가 후보는 개발용이며 최종 독립 테스트는 아직 확정되지 않았다.

## 후보 평가 및 학습 분리
국내 2번 자료의 endpoint_not_listed 또는 classification_data_missing, 일본 분류 근거 일치 및 P_candidate/N_candidate, 양국 동일 연결 SMILES 및 표준화 그룹 일치 조건으로 평가 후보를 구성한다. 국내 미수집은 제외. 동일 CAS 및 전하 중화/호변이성질체 canonical 그룹으로 모든 항목과 출처를 동시에 격리하고, 연결된 CAS/그룹을 전이적으로 격리한다. 동일 그룹·항목의 양성/비분류 충돌을 보류한다. 입체 SMILES는 특성 계산에 보존하고 다중 조각은 제외한다. 그룹은 중복 방지용이며 서로 다른 이성질체의 독성이 동일함을 뜻하지 않는다. 구조 신원 검토 및 scaffold/유사 구조 분리, 원문 출처 독립성 검증은 후속이다. 국내 분류자료 전체 없음, 미수집 및 불일치는 PU의 U에서 제외; 해당 항목 미기재만 U 후보. NITE 명시적 비분류는 N_candidate로 남기며 확정 N은 0. 근거 키워드는 검토 우선순위용이며 양성 또는 음성 확정 근거가 아니다. SMARTS는 일반 부분구조 플래그이며 검증된 독성 경고 규칙이 아니다.

## 선택: 탐색적 기준모델
```powershell
python research/kosha_msds/qsar_dataset.py baseline
```
고정된 Morgan radius=2/2048bit와 양성 후보 최대 Tanimoto 유사도로 국내(A), NITE(B), 통합(C)을 비교한다. 평가 그룹당 대표 1개, 훈련 후보만 사용, 튜닝 없음. 비분류 후보를 0으로 하는 탐색적 분류일치 PR-AUC/ROC-AUC이며 실제 독성 성능이 아니다. B/C는 NITE 내 분리 평가이지 독립 출처 외부 검증이 아니다. 최종 검증 라벨/독립 출처를 확정하기 전 연구 결과로 과대해석하지 않는다. RF, PU, Chemprop 및 본격 학습은 후속.

## 선택: 별도 국내 확대군
```powershell
python research/kosha_msds/qsar_dataset.py prepare-expansion
python research/kosha_msds/ghs_gap.py collect --run ghs_targeted_v07 --max-calls 500
```
NITE 정확 CAS 조회 원문과 해시, API 파라미터, CAS/ID를 검증 후 기존 국내 목록 밖에서 추가군을 고정. 기존 ghs_gap_v04와 섞지 않는다. 해당 코호트는 해외 분류로 선별되었으므로 독립적인 국내 학습 모집단이 아니다. 자동 학습 포함 금지. 한도는 기존 국내 API와 공유. 추가 조회 후 기존 확대군은 자동 변경하지 않으므로 필요시 --expansion-run ghs_targeted_v07b와 동일 수집 --run 지정. 구조 조회 캐시는 NITE에서 복사.

## 출력
qsar_dataset_v07: dataset_manifest.json, dataset_summary.json, dataset_counts.csv, structure_audit.csv, source_candidates.csv, evaluation_candidates.csv, review_queue.csv, features.npz, substructure_flags.csv, 선택 baseline_predictions.csv, baseline_metrics.csv.
ghs_targeted_v07: 기존 ghs_gap 방식의 inventory, selection, identity audit, 라벨 및 원문.
우선 build 산출물 전체를 압축 공유(.env 제외). 신규 코드는 단위 테스트 및 전체 실행의 로컬 검증이 필요하다.
