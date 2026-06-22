# Model and Data Policy

FlavoMine currently ships a trained LightGBM model and a curated positive family reference set for local development and small examples.

## Current Bundled Files

- `models/flavomine_protein_lgbm.strict_v1.joblib`
- `models/flavomine_protein_lgbm.strict_v1.meta.json`
- `models/family_reference/flavomine_positive_family_reference.faa`
- `models/family_reference/flavomine_positive_family_reference.metadata.tsv`
- `models/family_reference/flavomine_positive_family_reference.dmnd`

The current files are small enough for development use, but generated DIAMOND databases and embedding `.npz` files should not be treated as ordinary source files.

## GitHub Policy

The source repository should contain code, documentation, tests and small examples. Generated output directories and `.npz` embeddings should be ignored.

If model or reference files grow substantially, use Git LFS or GitHub release assets instead of ordinary Git blobs.

## PyPI Policy

For the first release, the project may include the small model and reference files if package size remains reasonable. If future models become large, prefer one of these approaches:

1. Add `flavomine download-models`.
2. Download model assets from GitHub releases.
3. Archive release models on Zenodo and document the DOI.

## Reproducibility

A publication release should archive:

- trained model
- model metadata
- family reference metadata
- scripts used to build the DIAMOND reference database
- benchmark labels and source-data tables
- exact software versions and commands
