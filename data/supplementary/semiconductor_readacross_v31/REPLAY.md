# Prepared-input reproduction instructions

## 1. Author: build the exact archive from your local repository

Use the same local checkout that contains successful v28/v29/v30/v31 results. No need to run any model again. Run these from repo root with the existing chemprop environment:
```powershell
git pull --ff-only
python data/supplementary/semiconductor_readacross_v31/pack_replay.py check-local
python data/supplementary/semiconductor_readacross_v31/pack_replay.py export --bundle outputs/kosha_msds/semiconductor_v31_replay.zip
python data/supplementary/semiconductor_readacross_v31/pack_replay.py verify --bundle outputs/kosha_msds/semiconductor_v31_replay.zip
```
The expected count is 61/61 frozen files. The archive contains only those manifest-listed CSV/JSON files and eight manifests, plus export_environment.json, not an entire private folder, checkpoints, credentials, or unrelated raw datasets. It preserves file bytes. If 61/61 fails, recover the missing original files, do not modify hashes or regenerate data to force a match. Do not delete previous outputs. Existing archive names cannot be overwritten by export.

### Release gate
Review the actual files and confirm the source licenses/data permissions for public redistribution of the curated records, CAS/SMILES, derived labels and provenance/evidence fields. Original review information may be subject to restrictions; this supplement does not authorize third-party redistribution. Document source-specific rights, database version, access dates, review criteria and provenance before deposition. If all necessary material may be distributed, the author can deposit the verified bundle as a persistent artifact, e.g. in the supplement directory (or a DOI archive); document its SHA-256, license and citation. Only after review:
```powershell
Copy-Item outputs/kosha_msds/semiconductor_v31_replay.zip data/supplementary/semiconductor_readacross_v31/semiconductor_v31_replay.zip
git add -- data/supplementary/semiconductor_readacross_v31/semiconductor_v31_replay.zip
git commit -m "Deposit rights-reviewed frozen prepared-input replay data"
git push
```
The export path is gitignored to prevent accidental publication. A partial bundle is not acceptable for model replay. If redistribution is restricted, use a controlled access or source-specific reconstruction pathway and state the restrictions in the paper; do not present the dataset as open.

## 2. Reader: run the independent public audit now
Clone the public repository and use verify_public.py as described in README. It requires Python only and checks AUC/AP/AP-N from sufficient rank data, 252 minority-pair AUCs and generic summaries.

## 3. Reader: exact prepared-input replay (once full archive is available)
Use the original source code from commit 8390427972e3c44a494d6b00366afb511438816d (v31 method freeze), or the current supplement snapshot with identical method files. The helper is only in the later supplement commit. Do not alter the historical source files. Record the chosen commit. Create a separate environment with original versions as recorded in SOURCE_LOCKS.md. Exact Python/transitive environment lock is incomplete; the full original platform has not been independently replicated. Package versions required for the v30/v31 historical checks: numpy==2.2.6, scikit-learn==1.7.2, rdkit runtime 2025.09.5, torch==2.6.0, tabpfn==6.2.0. Use a compatible original environment or reproduce it using platform-appropriate package installation; do not silently substitute versions. No TabPFN weight download is needed for v30/v31.
```powershell
$bundle = "data/supplementary/semiconductor_readacross_v31/semiconductor_v31_replay.zip"
python data/supplementary/semiconductor_readacross_v31/pack_replay.py verify --bundle $bundle
python data/supplementary/semiconductor_readacross_v31/pack_replay.py restore --bundle $bundle
python research/kosha_msds/semiconductor_readacross_v30.py smoke
python research/kosha_msds/semiconductor_readacross_v30.py run --run semiconductor_readacross_v30_replay
python research/kosha_msds/semiconductor_robustness_v31.py smoke
python research/kosha_msds/semiconductor_robustness_v31.py run --run semiconductor_robustness_v31_replay
```
The original directories remain locked and are read-only inputs for these runs. v31 checks and uses the ORIGINAL v30 frozen archive, not the newly rerun v30 output. Expect V30 COMPLETE and V31 COMPLETE and baseline parity checks. Compare key CSV metrics and score arrays numerically, not new manifest byte hashes (platform, line endings and run names may differ). Reproduction from prepared inputs does not reconstruct third-party databases or re-train historical neural weights. The complete 61-file archive has now been verified. A separate implementation of the v30 formulas in a different environment exactly reproduced Morgan-based scores within 1e-6 but not descriptor-based scores; see REPLAY_VERIFICATION.json. Full replay in the recorded Windows environment remains to be tested. Public deposit is pending source-specific rights review; see DATA_RIGHTS_REVIEW.md.

## 4. Source-level reproduction beyond this bundle
For v28 gate creation and earlier v20/v21/v24 preprocessing, consult the historical scripts and protocols in research/kosha_msds. The paper needs source-specific original database release identifiers, dates, admissibility/exclusion rules, original manual review audit, and access/redistribution terms. For v28 training reproduce its separate environment; for v29 training obtain the exact checkpoint from its upstream provider under the terms and match its checksum. Re-running old training may create different manifests; the frozen v30/v31 pipeline intentionally rejects altered historic inputs. Preserve both historical and rerun files separately. No promise of byte-identical retraining from raw sources.
