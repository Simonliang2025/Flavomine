# FlavoMine GitHub Release Audit

Audit date: 2026-05-26

Project path: `E:\project\kegg\FlavoMine`

Recheck date: 2026-05-27

Recheck result: local editable installation still succeeds with `python -m pip install -e . --no-deps`, and `flavomine -h`, `flavomine protein -h`, and `flavomine assign-family -h` all run successfully. Public registry installation with `pip install flavomine` or `conda install flavomine` is not expected to work until the package is formally released to PyPI or conda-forge.

## Summary

FlavoMine has been organized as an editable Python package with a unified command-line entry point:

```bash
flavomine -h
flavomine protein -h
flavomine assign-family -h
```

The README and packaging files now center on the two-step workflow:

```bash
flavomine protein
flavomine assign-family
```

The package is close to GitHub/PyPI readiness for a source release, but conda-forge release still needs dependency and recipe work, especially for DIAMOND and `fair-esm`.

## Files Added or Updated

- `README.md`
- `pyproject.toml`
- `environment.yml`
- `MANIFEST.in`
- `.gitignore`
- `LICENSE`
- `docs/release_to_conda.md`
- `docs/model_and_data_policy.md`
- `tests/test_cli_smoke.py`
- `flavomine/cli.py`
- `flavomine/paths.py`
- `flavomine/__init__.py`
- `flavomine/protein.py`
- `flavomine/assign_family.py`
- `bin/flavomine`

## Project Structure Audit

Present:

- `bin/flavomine`
- `flavomine/__init__.py`
- `flavomine/protein.py`
- `flavomine/assign_family.py`
- `flavomine/build_family_reference.py`
- `flavomine/cli.py`
- `flavomine/paths.py`
- `models/flavomine_protein_lgbm.strict_v1.joblib`
- `models/flavomine_protein_lgbm.strict_v1.meta.json`
- `models/family_reference/flavomine_positive_family_reference.faa`
- `models/family_reference/flavomine_positive_family_reference.metadata.tsv`
- `models/family_reference/flavomine_positive_family_reference.dmnd`
- `examples/test_20.protein.faa`
- `examples/test_20_out/`
- `README.md`
- `pyproject.toml`
- `environment.yml`
- `LICENSE`
- `MANIFEST.in`
- `docs/`
- `tests/`

No required top-level release file is currently missing.

## Installation Checks

### `python -m pip install -e .`

Status: passed.

Final verification command:

```bash
python -m pip install -e . --no-deps
```

Result:

```text
Successfully built flavomine
Successfully installed flavomine-0.1.0
```

The first full dependency install attempt timed out in this local environment after the editable install had already completed. The final no-dependency editable install confirmed that package metadata and entry points are valid.

### Package Metadata

```bash
python -m pip show flavomine
```

Key result:

```text
Name: flavomine
Version: 0.1.0
Editable project location: E:\project\kegg\FlavoMine
Requires: fair-esm, joblib, lightgbm, numpy, pandas, scikit-learn, torch
```

## CLI Checks

### `flavomine -h`

Status: passed.

### `flavomine protein -h`

Status: passed.

### `flavomine assign-family -h`

Status: passed.

## Example Run Checks

### `flavomine protein`

Command:

```bash
flavomine protein \
  --fasta examples/test_20.protein.faa \
  --outdir examples/test_20_out \
  --device cpu \
  --batch-size 1 \
  --threshold 0.95
```

Status: passed.

Important local note: an initial fresh ESM2 embedding run hit a CPU memory allocation error in this environment. The command now reuses an existing embedding file when `examples/test_20_out/input.esm2_embedding.npz` is present, and the quick-start command completed successfully with that cached embedding.

Warnings observed:

```text
InconsistentVersionWarning: LabelEncoder was pickled with scikit-learn 1.7.1 and loaded with scikit-learn 1.8.0.
UserWarning: X does not have valid feature names, but LGBMClassifier was fitted with feature names.
```

Release implication: pin or document the tested scikit-learn version for the final model release, or regenerate the model with the release environment.

Generated files in `examples/test_20_out/`:

```text
flavomine_protein_predictions.tsv
flavomine_protein_candidates.high_confidence.tsv
flavomine_protein_candidates.high_medium_confidence.tsv
flavomine_protein_candidates.score_ge_0.20.tsv
flavomine_protein_summary.json
input.esm2_embedding.npz
input.esm2_embedding.ids.tsv
```

### `flavomine assign-family`

Command:

```bash
flavomine assign-family \
  --fasta examples/test_20.protein.faa \
  --pred examples/test_20_out/flavomine_protein_predictions.tsv \
  --outdir examples/test_20_out \
  --threshold 0.95 \
  --threads 4
```

Status: blocked by missing external dependency.

Observed result:

```text
RuntimeError: DIAMOND executable not found in PATH: diamond
```

This is expected on the current machine because `diamond` is not installed or not available in `PATH`. The code now fails with a clear installation message instead of a low-level `FileNotFoundError`.

Generated or existing assign-family related files in `examples/test_20_out/`:

```text
flavomine_assign_family.sanitized.fasta
flavomine_assign_family.sanitize_report.tsv
flavomine_assign_family.log
```

Full assign-family output still needs to be verified after installing DIAMOND:

```bash
conda install -c conda-forge -c bioconda diamond
```

## Test Checks

Command:

```bash
pytest tests/
```

Status: blocked in the current Python environment because `pytest` is not installed.

Command:

```bash
python -m pytest tests/
```

Status: blocked with:

```text
No module named pytest
```

`environment.yml` now includes `pytest` for development environments. The smoke test is intentionally lightweight and does not download or run large models by default.

## Model and Reference File Sizes

Model files:

```text
models/flavomine_protein_lgbm.strict_v1.joblib                         7,831,060 bytes
models/flavomine_protein_lgbm.strict_v1.meta.json                          1,303 bytes
models/flavomine_protein_final_training_cv_predictions.tsv              6,419,347 bytes
```

Family reference files:

```text
models/family_reference/flavomine_positive_family_reference.faa         3,973,132 bytes
models/family_reference/flavomine_positive_family_reference.metadata.tsv 1,104,990 bytes
models/family_reference/flavomine_positive_family_reference.dmnd        4,068,694 bytes
```

Largest file found under `models/`: 7.83 MB.

No model or reference file currently exceeds 100 MB.

## Large File and Distribution Policy

Current model and reference files are small enough for GitHub from a file-size perspective. However:

- `.dmnd` files are binary generated artifacts and are ignored by `.gitignore`.
- `.npz` embedding outputs are ignored by `.gitignore`.
- `examples/*_out/` is ignored because it contains generated outputs and local run logs.

Recommended release policy:

- Keep small source reference FASTA/metadata files in the repository if licensing permits.
- Prefer distributing generated `.dmnd` databases through GitHub release assets or a documented build command.
- Use Zenodo/GitHub release assets if model size grows in later releases.
- Use Git LFS only if GitHub-hosted binary tracking is deliberately chosen.

## Hardcoded Path Audit

Command pattern checked:

```bash
rg -n "/home/liu_lab|/home/back_up|C:\\|D:\\|E:\\|liu_lab|back_up" README.md pyproject.toml environment.yml MANIFEST.in .gitignore LICENSE docs flavomine bin tests
```

Status: passed.

No private server paths or local Windows drive paths were found in source code, release docs, packaging files, tests, or README.

Note: ignored generated files under `examples/test_20_out/` may contain local absolute paths from previous local runs. These should not be committed.

## PyPI Readiness

Current status: mostly ready for a test/source release, with release caveats.

Ready:

- `pyproject.toml` exists.
- Editable install works.
- `flavomine` console script works.
- Core help commands work.
- README describes install, DIAMOND, quick start, output columns, score interpretation, biological interpretation boundaries, citation placeholder, license, contact, and roadmap.
- MIT license file exists.
- Basic smoke tests exist.

Must resolve or document before public PyPI release:

- Validate wheel and sdist builds with `python -m build`.
- Decide whether models and family reference binaries are packaged in wheels or distributed through release assets.
- Confirm package-data behavior outside editable installs.
- Pin or document tested versions for scikit-learn and LightGBM model compatibility.
- Install and test DIAMOND-backed `assign-family` in a clean environment.
- Remove ignored generated example outputs from the release commit unless intentionally published as expected outputs.

## conda-forge Readiness

Current status: not ready yet, but the route is documented in `docs/release_to_conda.md`.

Ready:

- `environment.yml` exists for local development.
- DIAMOND is documented as an external dependency.
- Future conda-forge process is documented.

Must resolve before conda-forge submission:

- Confirm whether `fair-esm` is available as a conda-compatible runtime dependency.
- If `fair-esm` is unavailable on conda-forge/bioconda, decide whether to package it separately, adjust dependency strategy, or split model embedding functionality.
- Declare `diamond` as a runtime dependency in the conda recipe.
- Validate that PyPI sdist/wheel includes the required package files.
- Confirm model/reference distribution policy for conda packages.
- Add CI tests that do not require large model downloads or GPU hardware.

## License Audit

`LICENSE` has been added as MIT.

No obvious vendored GFAnno, KIPEs, KIPEs3, or GPL code was identified during this release-structure pass. A deeper license audit is still recommended before public release, especially for any copied reference data, benchmark scripts, or model-training assets not reviewed here.

## Final Release Blockers

Before tagging `v0.1.0`, resolve:

1. Install DIAMOND and verify `flavomine assign-family` end to end.
2. Run `python -m build` and inspect sdist/wheel contents.
3. Decide whether `.dmnd` should be committed, generated, or distributed as a release asset.
4. Remove or keep out ignored generated outputs under `examples/*_out/`.
5. Pin or document model-compatible `scikit-learn` and `lightgbm` versions.
6. Add a clean-environment smoke test after installing from wheel.
7. Confirm licensing for curated reference data and trained model redistribution.
