# KM-RET v1.4 — 독립 외부 검증 준비 (2026-11-30)

## 확인된 v1.3 결과
사용자 ZIP all_data_benchmark_v13.zip SHA256 4899a9b6f35e0cdcbba732d75adf75a28b920b09fab295c129d568eb4567b604. 13개 파일 CRC 정상. 39 configurations, 468 model/ensemble records, 1800 base learner fits (usage records), validation/development predictions 58734/62478, 각각 468 metric records. v1.3 manifest hash 및 v1.2 manifest/best/development hash 일치. 각 AUC/AP 재계산 오차 <=1.2e-16, reference panel 동일. 신규 PU/PNU 모든 U 사용 기록 확인. 원본 모델/임베딩은 미제출, 재학습 검증 아님. C_combined fit P/N/U=1527/651/6621 (8799 endpoint records); STOT-RE N=15. CAS/SMILES/component/representation group split overlap 0; nonempty scaffold overlap 34. validation 502, development 534 (v1.2와 동일 reference). PNU25 validation .835725 vs PN .828912, development .702780 vs .705354, AP .649140 vs .647753. PNU50 .803447/.696973, PU .590384/.602519. PNU25 minus PN paired representation group bootstrap 2000 draws seed42: validation +.006813 95% interval [-.01656,.03707] (1995 valid); development -.002574 [-.04209,.03478] (2000 valid), seed별 AUC 평균 차이; scaffold/학습 불확실성 미반영. 차이 명확하지 않음. PNU25 validation STOT AUC .92580 vs PN .87486 (N=7), development .79515 vs .82788 (N=11). PNU25 development mutagenicity P recall=0, P-to-N 4/21 각 seed. 동일 cohort에서 U 활용 개선 확증 실패; bagging/weights도 변경되어 U 단독 효과로 해석 불가.

## 사전 고정 계획 (외부 자료 수집/검증 전)
- 기존 validation 1위 C_combined_PNU25 Morgan-SVM을 **잠정 주 모델**, 동일 알고리즘 C_combined_PN을 대조 모델로 고정. 각 4 endpoint, seeds 42/43/44. 다른 표현의 개발평가 우수성을 근거로 모델을 바꾸지 않음. 외부 결과로 재선정하지 않음. 모델이 실패하면 개발로 돌아가고 새 독립 평가 필요.
- 실무 screening은 P/U만 출력: v1.3의 per-seed P threshold 및 AD >= .4 적용, 나머지 U. N 출력 중지. 원래 기준은 탐색적이며 보장된 정밀도 아님. 순위 지표 macro ROC-AUC(4 endpoint 및 seed 동일 가중치), secondary AP/top10% precision/recall/precision/AD coverage. 새 자료 열기 전 검토자와 실무 요구 최소치 및 표본수 계획 확정. 단일-class endpoint면 전체 4 endpoint macro AUC 산정 불가. positive-only 패널은 탐지율 등 별도 기술. 외부 참조 라벨 검토자에게 예측 점수 공개하지 않음. P/N 분류 후보와 독성 확정 구분.
- v1.4a는 모델 lock 및 신규 구조 적격성 준비만 구현. 외부 라벨 수집/검토와 inference 및 점수 산출은 다음 단계. 구조 CSV에 원래 물질의 CAS/SMILES 및 구조 근거/확인 상태 필수. 기존 v0.7 source/evaluation ledger 전체와 CAS, canonical SMILES, connectivity, uncharged canonical tautomer group, Morgan fp hash, nonempty Murcko scaffold를 비교하고 transitive external group으로 hold. 기존 ledger 밖의 물질이나 원천 근거 중복은 별도 검토. 신규 구조의 strict scaffold panel을 계획하되 표본 확보 가능성은 미확인. 구조 독립성은 독성 근거 독립성 보장 아님. RDKit 동일 버전 사용.
- 외부 후보: ECHA Annex VI CLP 공식 Excel (https://echa.europa.eu/information-on-chemicals/annex-vi-to-clp). CMR 및 STOT-RE 해당 분류 P 후보; 빈 칸/해당 코드 없음은 U, 자동 N 금지. N 후보는 endpoint-specific explicit nonclassification 및 근거 심사 필요(예: ECHA CHEM 등록 dossier/CLH RAC 근거, OECD 시험 및 WOE, 출처 날짜/판정 근거 보존). 호주 HCIS는 ECHA 등 원천을 재사용하므로 독립 근거로 자동 간주하지 않음. NITE 최신 파일도 기존 사용 버전과 CAS/구조/원천 비교. 구조 확인 및 출처별 분류 기준 차이 검토. 원자료 비공개 유지.

## 실행
PowerShell, 기존 ghsfm 환경:
```powershell
git switch main
git pull --ff-only
conda activate ghsfm
python -m py_compile research/kosha_msds/external_validation_prepare.py
python research/kosha_msds/external_validation_prepare.py lock
```
lock은 기존 v1.3 24 local bundles와 입력 해시를 검사. 새 모델 학습 없음. outputs/kosha_msds/external_validation_v14/model_lock.json 생성. 사용자 환경에서 신규 코드 실행 전; 오류 로그 공유.
ECHA Annex VI 최신 Excel을 다운로드하여 그대로 공유. 원본 workbook 구조 확인 후 구조 조회 및 evidence review pipeline 설계. 구조 template/audit는 이후 실제 적격 구조 준비 시 사용:
```powershell
python research/kosha_msds/external_validation_prepare.py template
python research/kosha_msds/external_validation_prepare.py audit --structures path/to/reviewed_structures.csv
```
template은 CAS,SMILES,identity_source,source_url,identity_review. approved는 실제 구조 일치 확인 후 입력. 구조 audit는 라벨 및 점수 없음. 외부 패널/모델 평가 전 표본수, 실무 기준, reference protocol 확정 필요.
