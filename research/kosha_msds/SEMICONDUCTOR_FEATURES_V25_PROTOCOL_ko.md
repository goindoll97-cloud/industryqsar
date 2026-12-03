# v2.5 혈액독성 분자 특성 절제 실험

## 목적
v2.4 fix1의 동일 학습181(169P/12N), 검증45(39P/6N), 일반52(43P/9N), 고정 반도체 참조14 유지. 네 개 핵심 테스트 출처 NIST/NITE/NTP/AI-SHIPS 유지, 신규 독성자료/라벨 없음. 분자특성 문헌은 테스트 라벨 출처가 아니라 특성 정의 근거. 목표는 혈액/조혈계 STOT-RE 후보 순위. 독성 발생확률 또는 노출위험 아님.

## 특성 및 비교
M0 FP2048, M1 D25, M2 H17, M3 FP+D, M4 FP+H, M5 FP+D+H. H는 문헌 기전으로 직접 작성한 SMARTS 이진 motif로, 검증된 규제 구조경보가 아니다. arylamine/nitro/nitroso/hydroxylamine 6, glycol ether/ester/acid 3, phenol/catechol/hydroquinone/quinone 5, 일반 단백질 반응성 epoxide/aldehyde/Michael acceptor 3. 후자 3은 혈액특이성이 낮다. Gasteiger 부분전하는 근사 전하, 양자화학 HOMO/LUMO 아님. D는 RDKit 25개. 실제 fit 181에서 H17 중 7개 비상수 후보, 10개 무검출; 시험물질에만 존재하는 패턴을 학습한 것으로 주장하지 않음. 피처 계산은 SMILES만 사용; CAS/분류/출처/시험 결과는 입력 제외.

SVC C=1 RBF gamma=scale class_weight=balanced 고정. fold 학습자료에서만 결측 median, 상수/동일 열 제거, z scaling, 블록 총분산 보정(FP 포함이면 수치 블록 각각 FP 총분산과 일치, 수치 단독이면 총분산1). FP raw 유지. FP 추가 조합의 비교는 해당 스케일링을 포함한 특성 표현 비교이며 순수 구조 추가만의 효과라고 과장하지 않음. 상관관계는 fit 기술통계, 별도의 상관 기반 특성 선택 없음. 일반 반응성 및 기전 motif 중복 가능. 모델 계수/인과 기전 해석 금지.

## 선정/평가
fit-only Murcko scaffold 그룹(비고리 분자는 고정 component) StratifiedGroupKFold 3-fold, seeds42/43/44. 각 그룹 교차금지 및 양 클래스 요구. 54 fits(6x9), 평균 fold ROC-AUC, AP, 블록수, 모델 ID 순으로 단일 선정. 9 fold 점수는 독립 반복이 아니므로 SD 기술통계, 독립 CI/유의성 주장 금지. 선정 lock 후 M0와 선정 모델만 전체 fit 재학습 상태로 validation/general/reference 평가. M0 reference 점수 기존 결과와 허용오차1e-5 일치 요구. 평가집합을 본 후 모델 변경 금지. v24 기존 공개 소표본이므로 독립 신규 외부검증 아님. AD 기존 Morgan .4, validation precision .8 support10, 자동 완화 없음; 새 표현의 AD 자체를 검증한 것은 아님. A_NITE/B1_NTP AUC/AP, B2/미분류 영향 관찰 6종 recall@2/3/7(14종 reference-only pool). 미확인 음성 간주 금지.

## 실행 (Windows PowerShell)
```powershell
cd D:\semiconducterqsar
git pull --ff-only
conda activate chemprop
python research/kosha_msds/semiconductor_features_v25.py smoke
python research/kosha_msds/semiconductor_features_v25.py select
python research/kosha_msds/semiconductor_features_v25.py evaluate
$dir = "outputs/kosha_msds/semiconductor_features_v25"
Compress-Archive -Path "$dir/*.csv","$dir/*manifest.json" -DestinationPath "semiconductor_features_v25.zip" -Force
```
v24 fix1 원본 결과 폴더 유지. 정확한 SHA256 고정; 새 audit 불필요. select 결과 이미 존재하면 새 --run 이름 사용(같은 run으로 evaluate). 기존 파일 자동 삭제하지 않음. 본 스크립트 전체 로컬 실행은 미검증. 첨부 v24 ZIP에서 독립 확인: primary CAS/SMILES/component 278/278 각각 고유, fit Murcko/acyclic 그룹96개, 음성 그룹12개; 3 seeds 각 fold N=4, P=73/48/48(순서 무관). RDKit 2025.09.4 로컬에서 SMARTS 17개 파싱, 12개 예시 양/음 패턴 확인, D 함수 이름 확인, M0 reference score 최대 차이 6.22e-15. 사용자 환경 RDKit 2025.09.5이므로 최종 smoke 실행 필요. 신규 CV 성능 미산출.

## 산출물
cv_folds, cv_metrics, cv_predictions, cv_summary, feature_dictionary, fit_features, feature_coverage_fit, fit_feature_correlations, fold_preprocessing, selection_manifest, evaluation_metrics, evaluation_predictions, retrieval_metrics, thresholds, unseen_panel_motifs, evaluation_manifest, model bundles. 압축에는 모델 제외. 본 단계에서 실제 파일 생성/결과 수치는 사용자 실행 후 확인.

## 기전 근거
- arylamine/metHb: https://pmc.ncbi.nlm.nih.gov/articles/PMC4801648/
- nitrobenzene: https://www.ncbi.nlm.nih.gov/books/NBK600860/
- glycol ether category: https://pubmed.ncbi.nlm.nih.gov/22687990/
- benzene marrow metabolism: https://www.ncbi.nlm.nih.gov/books/NBK550158/
- general protein-binding motifs: https://pubmed.ncbi.nlm.nih.gov/23711092/
- Michael reactivity: https://pmc.ncbi.nlm.nih.gov/articles/PMC4106464/
- RDKit: https://rdkit.org/docs/GettingStartedInPython.html
