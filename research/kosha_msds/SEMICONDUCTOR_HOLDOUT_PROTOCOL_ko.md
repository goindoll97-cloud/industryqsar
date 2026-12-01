# KM-RET v1.5 — 일반 화학물질 학습 및 반도체 산업군 홀드아웃 (2026-12-01)

## 사용자 결정 및 연구 목적
2026-12-01 사용자는 이전 반도체/산업용 대체물질 전용 학습의 성능 한계를 고려하여, KOSHA+NITE 일반 화학물질 데이터로 모델을 학습하고 반도체 관련 물질을 별도 평가하는 연구를 선택했다. 산업 특화 전이 가능성과 국내 유해성 정보 공백 검토 효율성을 평가한다. 네 endpoint 전체에 같은 알고리즘 사용 원칙 유지. 현재 1위 후보 Morgan-SVM PNU25를 주 모델, 같은 Morgan-SVM PN을 대조 모델로 고정. 두 방식의 우열은 아직 확정되지 않았다. 기존 v1.4 ECHA 독립 검증 준비는 그대로 보존하고, v1.5를 우선 실행. 이번은 이미 검토된 역사적 산업 목록을 이용한 domain holdout이며 진정한 신규 외부 검증이 아니다.

## 입력
- GitHub data/supplementary/hematotoxicity_v18/dataset_B_semiconductor_249.csv (blob 02b5c6adf3ee249dc6ce534827ee452debfe9b93). 실제 파일 249개 행, 249개 고유 CAS, CAS checksum 정상. provisional_organic_single_component 134, outside_organic_single_component 114, unresolved_structure 1. 원래 공개 v0.18의 보수적 범위. 최신 비공개 확장 DB는 확보하지 않음.
- 위 249종 전부 제외 anchor로 사용. 반도체 관련 후보 목록이지 현재 실제 사용/노출 또는 입증된 대체물질 목록이 아님. 기존 혈액독성 라벨, 우선순위는 GHS label로 사용하지 않는다.
- 로컬 outputs/kosha_msds/qsar_dataset_v07/{dataset_manifest.json,source_candidates.csv,evaluation_candidates.csv,review_queue.csv}, optimization_benchmark_v12/training_manifest.json, all_data_benchmark_v13/{training_manifest.json,cohort_audit.csv,pool_partition_audit.csv,selection.json 등 manifest hashes에 기록된 CSV/JSON}. 이전 원본 및 결과 보존 필수. v1.3 원래 Morgan-SVM C=1,RBF,gamma=scale,balanced (기존 baseline) 고정, 새 tuning 없음. v1.3에서 정한 PNU25 bagging 및 weights 재사용. GPU/새 embedding cache 불필요.
- v1.3 C_combined 학습 P/N/U=1527/651/6621 (8799 endpoint records); 제거 후 실제 수는 audit에서만 확인. 원래 v1.3 model 및 embedding 파일은 필요 없음. v1.3 manifest 및 v1.2/v0.7 연계 해시 검증.

## 누출 방지 및 학습 설계
1. 원본 v0.7 두 ledger 전체 + v1.3 pool partition audit + 반도체 249 CAS에서 transitive union: CAS, canonical SMILES, connectivity, uncharged canonical tautomer group, identical Morgan fingerprint 및 기존 component/representation group. 구조가 없는 반도체 CAS도 제외 anchor. B 구조가 파싱되면 기존 scope hold 물질이라도 제외용 연결을 시도한다. 동일 CAS의 구조 불일치는 참조/예측 hold. v1.3 C_combined fit, validation, evaluation 중 반도체 연결 component 전체 제외(P/N/U와 모든 endpoint 포함), 각 split 간 component 교차 및 CAS 겹침 검사. v1.3에서 삭제된 행은 복원하지 않는다. 기본은 정확 동일성/표현 그룹 제외. 신규 B의 ChemBERTa token/embedding 재추출 없음(Morgan-only); 원래 token/embedding 그룹 연결은 보존. 유사 scaffold/근접 이웃의 일반화와 구분.
2. 고정 primary run의 optional strict-scaffold sensitivity: 반도체 anchor와 연결된 비어 있지 않은 Murcko scaffold를 transitive하게 추가 제외. 동일 scaffold이지만 다른 물질도 학습/validation/general evaluation에서 제외. 평가 화학물질 그룹 자체는 exact component 유지. primary와 strict의 성능 비교는 cohort 차이를 함께 보고. class 부족 시 실패하고 임의로 random split/threshold 변경하지 않음.
3. 남은 v1.3 fit에서 PN/PNU25 각 4 endpoint × 3 seed, 총 24 model bundles 재학습. PNU25는 v1.3 disjoint U chunks, P/N 전체 반복 및 U 전체 1회 이상 활용, weight mass P .5, N .375, U .125 per bag. PN은 기존 SVM, PNU25는 bagging/weights도 변경되므로 U 단독 인과 효과 아님. 동일 P/N anchors의 Morgan AD. 각 endpoint fit P/N/U >=10 요구. 이 조건을 만족하지 않는 경우 audit 결과를 공유하고 학습 중지.
4. 남은 일반 validation에서 P threshold만 결정: AD >=.4, empirical precision >=.8, support >=10; 불가능하면 P 판정 없음. N 출력 금지. 나머지는 U(판정 보류). 일반 validation/기존 개발평가와 반도체 참조 모두 동일 알고리즘으로 평가. 반도체 결과로 학습방식, 가중치, threshold를 재선정하지 않는다. 기존 v1.3 설정 선택은 이미 일부 패널 물질의 영향을 받았을 가능성이 있으므로 독립적인 성능 확증 아님.
5. 반도체 참조는 동일 CAS 및 canonical SMILES 일치한 v0.7 source ledger에서 P_candidate/N_candidate만 사용. 수동 rejection 제외, group 내 P/N 충돌 hold, 별도 CAS/구조의 유해성 라벨 전이 금지. endpoint당 exact component 대표 1개. 기존 B 구조 범위 외/구조 불일치 제외. B의 잠정 단일성분 구조 중 v0.7 동일 CAS 구조를 확인 못한 경우 provisional screening만 허용하고 근거 확인 선행. P/N 후보는 실제 독성/안전성 확정 아님. 이미 분석된 분류자료의 재사용이므로 근거 독립성 없음.
6. 국내 KOSHA status/label과 통합 참조를 별도 기록. 해외 P가 있고 KOSHA U라면 existing_overseas_positive_domestic_gap(직접 DB 대조로 발견 가능한 사례)으로 분리. 참조 P/N가 없는 물질은 explicit_unlabeled/no_eligible_reference/label conflict 등 구분. U를 음성 처리하지 않는다. 각 endpoint/seed의 AUC, AP, precision top10%, P recall/precision, coverage, AD fraction. single-class/no-reference의 AUC/AP 공란, 네 endpoint 모두 산출 가능한 경우만 macro. 표본수/불균형 및 paired comparison 해석 필요. 일반 평가와 산업군의 분포 차이는 동일 모델의 관찰 결과이지 인과 증명 아님.
7. semiconductor_triage.csv: 각 regime/CAS/endpoint 3 seed 평균 margin/SD, 최소 AD similarity 및 P vote 수. 명시적 P/N 참조 있는 물질은 reference_only 또는 기존 해외양성/국내공백으로 분리. 참조 미확인 및 구조 확인된 물질은 2/3 seed 이상 P flag인 경우 priority_evidence_review; 그 외 additional_evidence_needed. 구조 잠정/참조 충돌은 각각 verify_structure_first/resolve_reference_conflict. endpoint 내부 score 순위만 허용; endpoint 간 margin 비교/위험도 순위/안전한 대체물질 판정 금지. 높은 불확실성도 검토 필요. 추후 독립 근거 심사 및 동일 검토 예산에서 random/direct DB lookup/AI 우선순위 비교로 효율성 입증.

## 실행 (Windows PowerShell, 기존 ghsfm)
```powershell
cd D:\semiconducterqsar
git switch main
git pull --ff-only
conda activate ghsfm
python -m py_compile research/kosha_msds/semiconductor_holdout.py
python research/kosha_msds/semiconductor_holdout.py smoke
python research/kosha_msds/semiconductor_holdout.py audit
```
audit는 기존 249종 자동 읽기, 원본 해시 및 구조 중복 검사, 기존 split 차감 및 P/N/U/참조 수 확인. 기존 자료 파일이 필요하다. TRAIN BLOCKED가 출력되면 train을 실행하지 말고 audit ZIP 또는 로그 공유. 모델 학습 없음. smoke는 합성 입력의 exact/strict scaffold 제외, PN/PNU fit, undefined macro 처리 검증용. 코드 신규 추가 및 정적 검토만 완료; 실제 로컬 실행은 아직 미확인.

```powershell
python research/kosha_msds/semiconductor_holdout.py train
python research/kosha_msds/semiconductor_holdout.py evaluate
Compress-Archive -Path "outputs/kosha_msds/semiconductor_holdout_v15/*.csv","outputs/kosha_msds/semiconductor_holdout_v15/*.json" -DestinationPath "semiconductor_holdout_v15.zip" -Force
```
audit/train/evaluate는 결과/manifest 해시로 연결; 기존 실행 덮어쓰기 금지. 새 run은 --run semiconductor_holdout_v15_retry 등 동일하게 세 명령에 지정. CPU SVM. model 파일은 로컬 유지. ZIP은 실제 결과 확인용. strict-scaffold는 기본 실험 결과 확인 후 별도 실행:
```powershell
python research/kosha_msds/semiconductor_holdout.py audit --strict-scaffold --run semiconductor_holdout_v15_strict
python research/kosha_msds/semiconductor_holdout.py train --strict-scaffold --run semiconductor_holdout_v15_strict
python research/kosha_msds/semiconductor_holdout.py evaluate --strict-scaffold --run semiconductor_holdout_v15_strict
```
기본 audit의 class 실패, reference 부족 또는 구조 불일치가 심하면 먼저 자료 보완. 실험 결과에 따라 독립 근거 확인, 대체 후보 확인, 비유기/혼합물 별도 평가, Harada 비교 및 동일 bag/weight 통제 U 실험을 계획한다. 실제 산업 활용/건강 개선은 입증 전 주장하지 않음.

## v1.5 audit 정정 (2026-12-01)
실제 사용자 smoke 통과 후 audit에서 RDKit 2025.9.5/2025.09.5 표기 차이와, 확장된 exact component에서 동일 split/endpoint에 복수 v1.3 대표행이 존재하는 문제가 순차적으로 확인됨. 버전 표기는 packaging.version.Version으로 정규화(실제 다른 버전 차단 유지). 동일 split/endpoint/component의 P/N 동일 라벨은 결정론적 CAS/SMILES 순 대표 1개, P 또는 N과 U 혼재 시 기존 P/N 대표 유지(U 라벨 변경 없음), U끼리는 대표 1개, P/N 충돌은 그룹 해당 endpoint 전체 hold. 반도체 연결 제외 및 split 간 component overlap 검사는 중복 정리 전후에 그대로 강제. 새 라벨 도입, v1.3 제외 행 복원 금지. purged_cohort.csv에 exclusion_reason, representative_CAS, merged_group_size, 원래 component/representation_group 보존. audit manifest에 제외사유별 수와 전후 행수 기록; cohort 전체 행 수 보존 검사. synthetic smoke에 5개 중복 유형 및 cross-split hard failure 검사 추가. 사용자 재실행 전이며 실제 중복 건수 및 참조 표본수 미확인. 새 코드 pull 후 smoke/audit 실행. 실패 시 로그 공유; TRAIN BLOCKED면 중단.
