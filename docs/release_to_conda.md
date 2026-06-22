# Releasing FlavoMine to conda-forge

This document records the planned release path. Do not submit to conda-forge until the GitHub repository, model distribution policy and dependency metadata are stable.

## Step 1. Clean the GitHub Repository

Confirm that the repository contains source code, examples, documentation, tests, license and packaging metadata. Avoid committing generated output directories, `.npz` embeddings, logs, temporary files and large binary databases unless a deliberate Git LFS or release-assets policy is in place.

## Step 2. Create a Tagged Release

```bash
git tag v0.1.0
git push origin v0.1.0
```

## Step 3. Build and Upload to PyPI First

```bash
python -m build
twine upload dist/*
```

## Step 4. Create a conda-forge Recipe

Use `grayskull` after the PyPI package is available:

```bash
conda install -c conda-forge grayskull
grayskull pypi flavomine
```

## Step 5. Submit to conda-forge staged-recipes

1. Fork `conda-forge/staged-recipes`.
2. Add the generated recipe under `recipes/flavomine/`.
3. Open a pull request.
4. Wait for CI.
5. Respond to reviewer comments.

After the recipe is merged into `conda-forge/staged-recipes`, conda-forge will create a feedstock repository and build/upload packages automatically.

## Step 6. User Installation After Acceptance

```bash
conda install -c conda-forge flavomine
```

## Dependency Notes

`flavomine assign-family` requires DIAMOND, so the conda recipe needs a runtime dependency on `diamond`.

FlavoMine imports `esm` from the `fair-esm` PyPI package. If conda-forge does not provide a compatible package, the release plan must resolve this before submission. Options include finding an available conda package, packaging the missing dependency first, or changing the model backend to dependencies already available on conda-forge.
