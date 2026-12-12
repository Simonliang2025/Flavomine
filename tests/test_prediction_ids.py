import pandas as pd
import pytest

from flavomine.assign_family import infer_prediction_id_column


@pytest.mark.parametrize("col", ["protein_id", "query_id", "clean_id", "id", "sequence_id"])
def test_single_alias(col):
    assert infer_prediction_id_column(pd.DataFrame({col: ["a"]})) == col


def test_protein_output_merges_once_and_preserves_misses():
    table = pd.DataFrame({"protein_id": ["a", "b"], "query_id": ["a", "b"]})
    key = infer_prediction_id_column(table)
    hits = pd.DataFrame({"query_id": ["a"], "best_ref_id": ["ref"]})
    joined = table.rename(columns={key: "query_id"}).merge(hits, how="left", on="query_id")
    assert joined.columns.is_unique
    assert joined.best_ref_id.isna().tolist() == [False, True]


def test_conflicting_ids():
    with pytest.raises(ValueError, match="Conflicting"):
        infer_prediction_id_column(pd.DataFrame({"protein_id": ["a"], "query_id": ["b"]}))
