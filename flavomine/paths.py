#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Path helpers for bundled FlavoMine model and reference files."""

from __future__ import annotations

import os
from pathlib import Path


def project_root() -> Path:
    return Path(__file__).resolve().parents[1]


def model_dir() -> Path:
    env_dir = os.environ.get("FLAVOMINE_MODEL_DIR")
    if env_dir:
        return Path(env_dir).expanduser().resolve()
    return project_root() / "models"


def default_protein_model() -> Path:
    return model_dir() / "flavomine_protein_lgbm.strict_v1.joblib"


def default_family_reference_dir() -> Path:
    return model_dir() / "family_reference"


def default_family_db_prefix() -> Path:
    return default_family_reference_dir() / "flavomine_positive_family_reference"


def default_family_metadata() -> Path:
    return default_family_reference_dir() / "flavomine_positive_family_reference.metadata.tsv"
