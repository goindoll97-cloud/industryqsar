# Source inventory and exact checksums

The four actual submitted complete-result ZIPs were opened and CRC tested. The initial four result ZIPs contained 48 manifest-linked files plus eight manifests. The subsequent complete replay ZIP contains all 53 linked files plus eight manifests (61/61); all five previously missing files now match their expected SHA-256. No missing records were imputed or reconstructed.

| Archive | SHA-256 |
|---|---|
| semiconductor_integrated_v28.zip | 86c70042ab8f19b35ef221394e3a987360c7d47ebd6c2c6405d794b92ef626d1 |
| semiconductor_fewshot_v29_fix1.zip | 5e530bf72def926d64f4273e82a27eb23733e5da8fba853c1e724602b6e700fe |
| semiconductor_readacross_v30.zip | 4704c40645d65f1d91ccf2133ebd87c46d97b30d5da963520aeb11d1a7ac1839 |
| semiconductor_robustness_v31.zip | 4b658649c8f6e63a35fb2df91242b9b500c55e0b2f44ca78c95bcaf039c792e5 |

The actual 8 manifest hashes and full 61-file allowlist logic are in pack_replay.py. A combined partial result bundle was created locally from these exact ZIPs (56 files; SHA-256 b8c1f6808e76923fccfc55813f48d04f2765fb3e3f9aa59d1f9b72568e2e465f), not publicly deposited.

## Previously missing prepared input files — now verified

| Relative path under outputs/kosha_msds | Expected SHA-256 |
|---|---|
| semiconductor_integrated_v28/primary.csv | 05b07d9f59be7bd3b7344c161ba2c2e92b6c6899f7495d438150deb9d8dd2578 |
| semiconductor_integrated_v28/reference.csv | 2adfd04020b04160d1a08af8ee02f220071a5e9770b4da4860066c05daca4d09 |
| semiconductor_integrated_v28/fit_labels.csv | 5516f98cf5b90e6249fb09e45f51cdb481d3f89b20eb0e662e8d57d0141cf348 |
| semiconductor_integrated_v28/aux_exclusion.csv | 4e0f36c923d8a1288babb6be8085c3e939b81b0828fec4aec300dad73bdf5393 |
| semiconductor_fewshot_v29_fix1/fold_membership.csv | 200c07b7026eaf2eee730b0fef586ece6f7110be4f68cf4f54cc4a64dc8e5878 |

Upstream v28 gate references semiconductor_blood_v20 (7 locked artifacts), semiconductor_nist_v21 and semiconductor_reference_v24_fix1. Exact upstream checks are preserved in gate_manifest.json and original scripts. Source snapshots and original label-adjudication records not supplied. Source study-ID independence is unresolved; molecular/component isolation only.

## Model and environment locks

Historical v30/v31: numpy 2.2.6, scikit-learn 1.7.2, RDKit runtime 2025.09.5, torch 2.6.0, tabpfn 6.2.0. The earlier v28 used sklearn 1.8.0, torch 2.6.0+cpu, joblib 1.5.3. Python minor version, full transitive packages and OS details were not frozen in the original manifest; the exporter records its own current environment separately. v30/v31 do not load TabPFN weights, but version locks require the recorded packages. Historical v29 checkpoint SHA: 2d0fbd257a5a274f2a219836d5a68e9c27224845936b4685d85dd42e2b8092aa (weights not redistributed; obtain through upstream access and terms for v29 training).

Historical code raw SHA-256 (Windows CRLF):
- semiconductor_fewshot_v29.py b4f605bcb868141be932abd458a649ddbfbf20610936744ba5044afc21e313b2
- semiconductor_features_v25.py b389777cd2faa640912263b7f3c86eef1b0c205ead3a969163f65ad170b65b89
- semiconductor_readacross_v30.py b9adeb4b1f7681ce479ae63aa29a9edec1a0cf8ed3f812d2a920ef509fb96c74
- semiconductor_robustness_v31.py 7dcb757b392431ac948a1eb75f9288be843edbc4d9b67b173c5a848ab463952e

v30/v31 permit only exact LF/CRLF code equivalence for historical imports, not other changes. Prior results and manifests remain byte-for-byte locked. Original algorithms are retained on GitHub, not rewritten in this supplement.

## Complete archive verified
`semiconductor_v31_replay.zip` (907939 bytes), SHA-256 `aaa042a212442d75f09cbfb101ee77024978224da4914def8e5b26b6de94b496`. All 61 frozen files and CRC verified; one additional export environment record. Export environment Python 3.11.12, Windows AMD64, SciPy 1.15.2, RDKit package 2025.9.5, joblib 1.5.3, and other recorded versions above. Export environment is not proof of the original full transitive environment. See [REPLAY_VERIFICATION.json](REPLAY_VERIFICATION.json) for structural and cross-environment numerical checks. Public deposit pending [rights review](DATA_RIGHTS_REVIEW.md).
