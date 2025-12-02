# tests/test_score_modules.py
from score_modules import ModuleSpec, apply_scoring, score_presence_any, score_all_required, score_weighted_sum

def test_presence_any():
    m = ModuleSpec(name="M", ko={"K1","K2"}, rule="presence_any")
    assert score_presence_any({"K1"}, m) == 1
    assert score_presence_any({"K3"}, m) == 0

def test_all_required():
    m = ModuleSpec(name="M", ko={"K1","K2"}, rule="all_required")
    assert score_all_required({"K1","K2","K9"}, m) == 1
    assert score_all_required({"K1"}, m) == 0
    assert score_all_required(set(), m) == 0

def test_weighted_sum_raw_and_threshold():
    # Raw sum when no threshold
    m_raw = ModuleSpec(name="M", ko={"K1","K2"}, rule="weighted_sum", weights={"K1":1.5,"K2":0.5})
    assert score_weighted_sum({"K1"}, m_raw) == 1.5
    assert score_weighted_sum({"K2"}, m_raw) == 0.5
    assert score_weighted_sum({"K3"}, m_raw) == 0.0

    # Thresholded to binary
    m_thr = ModuleSpec(name="M", ko={"K1","K2"}, rule="weighted_sum", weights={"K1":1.5,"K2":0.5}, threshold=2.0)
    assert score_weighted_sum({"K1","K2"}, m_thr) == 1.0
    assert score_weighted_sum({"K1"}, m_thr) == 0.0

def test_apply_scoring_dataframe_shape_and_values():
    ko_by_strain = {"A":{"K1","K2"}, "B":{"K2"}, "C":{"K9"}}
    modules = [
        ModuleSpec(name="Any", ko={"K2","K3"}, rule="presence_any"),
        ModuleSpec(name="All", ko={"K1","K2"}, rule="all_required"),
        ModuleSpec(name="W", ko={"K1","K9"}, rule="weighted_sum", weights={"K1":1.0,"K9":2.0}, threshold=2.0),
    ]
    df = apply_scoring(ko_by_strain, modules)
    assert list(df.columns) == ["Any","All","W"]
    assert df.loc["A","Any"] == 1
    assert df.loc["A","All"] == 1
    assert df.loc["A","W"] == 0.0
    assert df.loc["B","Any"] == 1
    assert df.loc["B","All"] == 0
    assert df.loc["B","W"] == 0.0
    assert df.loc["C","Any"] == 0
    assert df.loc["C","All"] == 0
    assert df.loc["C","W"] == 1.0
