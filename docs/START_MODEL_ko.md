# 모델 시작 안내 — v0.32 (예비 스크리닝 실행 환경)

**GitHub main ZIP 다운로드 후 압축을 푼 상태에서 실행.** 기본 입력은 저장소에 포함된 v0.31 A 33종/B 102종이다. 최종 349/8,110/2,519 자료를 대체하지 않으며, 본 실험이나 검증된 독성 예측기가 아니다.

## Windows (권장)
Python 3.11, 3.12 또는 3.13을 설치하고, 저장소 루트의 `start_model.bat`를 더블 클릭한다. 첫 실행에서 인터넷으로 패키지를 설치한다. 별도 가상환경(.venv-hematotoxicity)을 만들며 GPU가 필요 없다. 실패하면 콘솔 메시지를 확인한다.

## 직접 실행 / macOS, Linux, JupyterLab 터미널
저장소 루트에서 다음을 실행한다(Windows는 가상환경 Python 경로를 .venv-hematotoxicity/Scripts/python.exe로 변경).
```sh
python -m venv .venv-hematotoxicity
.venv-hematotoxicity/bin/python -m pip install -r data/supplementary/hematotoxicity_v031/requirements_model.txt
.venv-hematotoxicity/bin/python data/supplementary/hematotoxicity_v031/run_pilot.py
```
기존 Python 환경 사용 시 `python -m pip install -r data/supplementary/hematotoxicity_v031/requirements_model.txt` 후 `python data/supplementary/hematotoxicity_v031/run_pilot.py` 실행. Windows 명령 프롬프트의 `start_model.bat --ht13` 또는 Python 명령에 `--ht13` 추가하면 HT11~13 탐색 민감도 분석. 기본은 HT01~10.

## 실행 내용
- CAS 및 연결성 중복/교집합, 구조 키, 물질별 제목/출처 URL 존재, B의 비라벨 상태 검사. 출처의 독립 검증을 대신하지 않음.
- RDKit 구조 검출 테스트 31건, 기존 HT 계산표와 대조. HT13 옵션에서 추가 11건 검증.
- Morgan radius 2, 2048 bits. Tanimoto >= 0.5 단일연결 구조군을 만든 뒤 그룹 전체를 제외하는 교차검증. A만 학습, B는 미확인 배경 및 순위 산정용.
- 최대 Tanimoto, Morgan Tanimoto-kernel One-Class SVM, HT exp(-Hamming count) kernel One-Class SVM, 두 kernel 0.5:0.5 결합 One-Class SVM. 기본 nu=0.1. 고정 탐색 설정이며 최적화 결과가 아님.
- 홀드아웃 그룹과 B를 함께 순위화. 상위 5%, 10% (ceil) 회수율 및 enrichment factor, 순위분율. 10자리 반올림 후 동점 내 무작위 순위의 기대값을 부여. B를 음성으로 계산하지 않음.
- 전체 A를 재학습하여 B를 모델별 순위화. 모델 간 원점수 비교/독성확률 해석 금지. HT 모두 0인 물질도 미확인이다.

## 결과 파일
`data/supplementary/hematotoxicity_v031/results/<UTC 실행시각>/`
- retrieval_metrics.csv: 네 모델의 홀드아웃 비교
- candidate_ranking.csv: 네 모델별 B 순위 및 동점범위
- holdout_predictions.csv, fold_membership.csv: 검증 재현 기록
- model_features.npz, features/: 계산된 모델 특성
- run_manifest.json: 설정, 버전, 입력 및 코드 SHA-256, 제한사항

기본 및 HT13 로컬 실행 검증: Python 3.13.5, RDKit 2025.09.4, NumPy 2.3.5, scikit-learn 1.8.0. A33/B102, 구조군 30개, 최대 그룹 2종. Windows 배치 자체는 Windows 환경에서 미실행. 예비 회수율은 낮으며 독립적인 검증이나 결합 효과 입증 결과가 아니다. 본 실험에서 descriptor 유래 연구와 검증물질의 중복을 점검하고 모델/특성 설정을 동결해야 한다.

## 전체 데이터로 교체 (최종 정제 후)
기존 원본을 새로 수집하거나 임의로 대체하지 않는다. CAS, SMILES 및 물질명, 구조 검증 키를 포함하는 적격 A/B CSV와 각 물질에 대응하는 CAS, title, source_url을 포함한 근거표/출처표를 준비한다. B final_label은 공란, A/B는 중복 제거. 출처 제목/URL 검사는 실제 근거 검증이 아니다. 동일 디렉터리에는 쓰지 않으며 사용자 지정 출력은 새 폴더여야 한다.
```sh
python data/supplementary/hematotoxicity_v031/run_pilot.py --a curated_A.csv --b curated_B.csv --a-evidence A_evidence.csv --b-provenance B_provenance.csv --acknowledge-curated --out results/full_exploratory
```
현재 349종 전체 A와 2,519종 전체 스크리닝 원본은 저장소 미공개. 사용자 제공 자료도 이 실행기의 성능을 자동 확정하지 않는다.

## v0.33 — 학습 및 일반화 진단 (선택 옵션)

PowerShell: `.\start_model.bat --diagnostics --ht13` (13개) 또는 `.\start_model.bat --diagnostics` (10개).
기존 실행 방법과 결과 파일을 유지하고 진단 파일 3개를 추가한다. 진단 옵션은 학습 알고리즘이나 설정을 변경하지 않는다.

| 방법 | 학습 | 평가 |
|---|---|---|
| resubstitution | A 전체 33종 | 학습에 포함된 A를 다시 평가 (낙관적 학습 적합도 진단, 일반화 성능 아님) |
| leave_one_compound_out | A 32종 | 제외된 A 1종 (33회) |
| leave_one_group_out | A 31~32종 | 제외한 구조군의 A (30회) |

공정한 비교를 위해 세 방법 모두 각 참조물질 1종 + 동일한 B102종의 103종 순위 풀을 사용한다. 기존 retrieval_metrics.csv의 구조군 검증은 그룹 전체 + B로 평가하므로 일부 순위가 달라질 수 있다. resubstitution에서 Maximum Tanimoto는 자기 자신과 비교하므로 100% 회수율이 당연하며 독립 검증이 아니다. OCSVM decision>=0 비율은 분류 민감도가 아니며 수치 오차로 경계 부근에서 변할 수 있다.

- diagnostic_summary.csv: 3가지 평가 × 4개 모델의 12행 비교.
- diagnostic_predictions.csv: 참조물질별 점수, 학습 포함 여부, 최대 학습 유사도, HT 검출, 동점 보정 순위 (396행).
- diagnostic_by_ht.csv: 특화 구조 미검출/검출 집단별 진단.

기본 10개 및 13개 옵션을 로컬 Python 환경에서 실행 확인했다. 13개 예비 결과에서 Recall@10%는 resubstitution / compound-out / group-out 순서로 Maximum Tanimoto 100/18.18/3.03%, Morgan OCSVM 100/12.12/6.06%, HT OCSVM 7.92/7.92/7.92%, Morgan+HT OCSVM 6.06/6.06/6.06%. 무작위 기대값 11/103(약 10.68%). 기존 group-out 성능 파일은 유지된다. 데이터가 잠정이고 B는 음성자료가 아니므로 결과는 학습 적합도 및 참조 회수율 진단에만 사용한다.

## v0.34 — 독성학적 구조 추가 점수 예비실험

PowerShell (13개 특화 변수): `.\start_model.bat --mechanism-bonus --ht13`. 기본 10개는 `.\start_model.bat --mechanism-bonus`. 기존 진단 파일도 원하면 `--diagnostics`를 추가한다.

새 방식은 S = Maximum Tanimoto + b × I(HT 중 하나라도 검출)로, b=0.10을 주 탐색 설정, 0.25를 민감도 분석 설정으로 사전에 고정한다. 경험적 가정이며 최적 가중치가 아니다. 두 방식 모두 학습 참조물질과의 최대 Tanimoto를 기반으로 하고, alert 미검출 시 원점수가 변하지 않는다(상대 순위는 달라질 수 있음). 여러 alert를 중복 가산하지 않는다. 점수는 1을 초과할 수 있고 독성 확률이 아니다. HT alert 자체의 이진 점수도 통제 기준선으로 포함한다. 신규 세 방식은 규칙 기반이며 학습형 독성 예측 모델이 아니다.

기존 네 모델과 신규 세 방식 총 7개를 v0.33의 동일한 세 평가 방식(참조물질 1개 + 동일 B 전부)으로 비교한다. 데이터, 기본 커널, nu, 그룹화 조건, 기존 결과 파일은 변경하지 않는다. 독성학적 구조의 근거는 v0.30/31 문헌 및 SMARTS를 그대로 사용한다. 신규 연속형 descriptor의 문헌 근거 보완과 전체 원본 확보는 이번 범위 밖이다.

신규 결과 파일:
- bonus_summary.csv: 21행, 세 평가 × 7개 방식의 Recall/EF/순위
- bonus_predictions.csv: 693행, 물질별 검증 점수 및 Tanimoto 대비 순위 변화
- bonus_by_ht.csv: 특화 구조 검출/미검출 집단별 성능
- bonus_candidate_ranking.csv: 714행, B 전체 물질의 7개 방식 순위 및 검출 HT ID
- bonus_feature_coverage.csv: HT10 또는 HT13 전체 검출빈도 및 any_alert

로컬 Python 실행 결과 (A33/B102, 13개 HT, matched-pool Group-Out): Maximum Tanimoto 3.03%, Morgan OCSVM 6.06%, HT OCSVM 7.92%, Morgan+HT OCSVM 6.06%, alert 단독 33.75%, b=0.10 23.23%, b=0.25 29.29% (Recall@10%). 10개 HT에서 신규 세 방식은 각각 30.99%, 20.20%, 26.26%. 두 조건 모두 점수 불변성, 출력 행수 검증 완료. 단독 alert 기준선이 결합 방식보다 높으므로 결합 기여 입증 불가. 문헌 유래 구조와 참조물질의 근거 중복을 배제하지 못했고 B가 음성이 아니므로 독립적인 독성 예측 성능은 아니다. HT 미검출 참조물질의 회수율도 별도로 확인해야 한다. Windows 배치 자체 및 GitHub CI는 이번에 실행하지 않았다.

## v0.35 — 문헌 참고 연속형/수치형 descriptor 예비실험

PowerShell: `.\start_model.bat --continuous --ht13` (기본 HT10은 `--ht13` 생략). 기존 `--diagnostics`, `--mechanism-bonus`와 동시 실행 가능.
일반 물성 6개(MolWt, TPSA, HBD, HBA, RotB, FractionCSP3)와 문헌 참고 물성 3개(LogP, Gasteiger 최소/최대 부분전하)를 구분한다. 일반 물성은 대조군이고, 문헌의 전자적 descriptor와 RDKit 부분전하는 동일하지 않다. 직접 계산 가능한 탐색 대리지표이며 골수독성 특이성은 확인되지 않았다. HOMO/LUMO, 산화환원전위, pKa, 대사산물은 계산하지 않는다. 정확한 문헌과 검토 범위는 Continuous_Literature.csv, Continuous_Descriptor_Master.csv에 기록.

각 fold에서 A 학습자료만 평균/표준편차를 산정하고 상수열을 제외한다. RBF 유사도 exp(-평균 표준화 제곱거리/2), 최근접 참조물질 최대 유사도, 동일 참조물질에 대한 Morgan/문헌 참고 RBF 50:50 결합, HT 검출 시 0.10 가산점을 비교한다. 가중치 고정, 튜닝 없음. 7개 방식, v0.33과 동일한 1개 참조 + B 순위 풀 및 세 평가 방식. 기존 4개 OCSVM/Tanimoto 기본 결과도 별도 저장한다. 최근접 참조 유사도는 독성 학습/확률이 아니다.

결과: continuous_summary.csv (21행), continuous_predictions.csv (693행), continuous_by_ht.csv, continuous_candidate_ranking.csv (714행), continuous_features.csv (135행), continuous_fold_audit.csv. HT10/13 실제 Python 실행 완료, 행수/누출/기존 3개 기준선 회수율 일치 검증. HT13 Group-Out Recall@10%: max Tanimoto 3.03%, HT alert 33.75%, Tanimoto+0.10 23.23%, generic_nn 15.15%, informed_nn 15.15%, morgan_informed_nn 15.15%, morgan_informed_bonus 30.30%. HT 미검출 A24종에서 informed_nn 20.83%, 기존 max Tanimoto 4.17%, 결합+가산 12.50%. HT10에서 결합+가산 27.27%. 독립적인 최종 검증이 아니고 구조 alert 단독 기준선을 넘지 못함. 전체 A/B 원본 확보 및 문헌 중복 감사 미완료; Windows 배치/CI 별도 실행 안 함.
