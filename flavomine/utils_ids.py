"""Identifier normalization helpers for FlavoMine."""

from __future__ import annotations

import re


ISOFORM_SUFFIX_RE = re.compile(r"(\.t[0-9]+|\.p[0-9]+|-R[ABC])$")


def normalize_gene_id(identifier: object) -> str:
    """Strip common transcript/protein isoform suffixes without changing IDs in place."""
    if identifier is None:
        return ""
    text = str(identifier).strip()
    return ISOFORM_SUFFIX_RE.sub("", text)


def shorten_label(identifier: object, max_chars: int = 18) -> str:
    """Shorten long labels for figures only."""
    text = str(identifier)
    if len(text) <= max_chars:
        return text
    return text[: max_chars - 3] + "..."
