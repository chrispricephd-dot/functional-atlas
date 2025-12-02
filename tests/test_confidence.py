from score_modules import ModuleSpec, apply_scoring_with_confidence

def test_confidence_with_redundancy_groups():
    m = ModuleSpec(
        name="M",
        ko={"K1","K2","K3"},
        rule="presence_any",
        redundancy_groups=[{"K1","K2"},{"K3"}],
        alpha=0.7
    )
    ko_by_strain = {
        "A": {"K1"},         # hits group1 → 1 independent hit
        "B": {"K1","K2"},    # still 1 independent hit (same group)
        "C": {"K1","K3"},    # 2 independent hits (two groups)
        "D": set(),          # 0 hits
    }
    df = apply_scoring_with_confidence(ko_by_strain, [m])
    assert df.loc["A","M"] == 1
    assert df.loc["B","M"] == 1
    assert df.loc["C","M"] == 1
    assert df.loc["D","M"] == 0
    assert df.loc["A","M__confidence"] < df.loc["C","M__confidence"]
    assert abs(df.loc["A","M__confidence"] - df.loc["B","M__confidence"]) < 1e-6

def test_confidence_penalty_on_all_required():
    m = ModuleSpec(name="Req", ko={"K1","K2"}, rule="all_required", alpha=0.7)
    df = apply_scoring_with_confidence({"X":{"K1"}}, [m])
    assert df.loc["X","Req"] == 0
    assert df.loc["X","Req__confidence"] < 0.6
