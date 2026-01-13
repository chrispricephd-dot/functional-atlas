import pytest

from score_modules import (
    ModuleSpec,
    score_weighted_fraction,
    score_binary_required,
    score_anchor_plus_support,
    score_module,
    compute_confidence,
    compute_required_fraction_stepwise,
    apply_scoring_with_confidence,
)


def test_weighted_fraction_scores_and_confidence():
    module = ModuleSpec(
        name="butyrate_like",
        required_kos={"K00929", "K00634"},
        supporting_kos={"K01034"},
        rule="weighted_fraction",
        required_weight=0.8,
        supporting_weight=0.2,
        present_threshold=0.3,
        high_conf_threshold=0.8,
    )
    all_hits = {"K00929", "K00634", "K01034"}
    partial_hits = {"K00929"}  # missing one required and all supporting

    score_all = score_module(all_hits, module)
    conf_all = compute_confidence(score_all, module.present_threshold, module.high_conf_threshold)
    assert score_all == pytest.approx(1.0)
    assert conf_all == pytest.approx(1.0)

    score_partial = score_module(partial_hits, module)
    conf_partial = compute_confidence(score_partial, module.present_threshold, module.high_conf_threshold)
    # required_fraction = 0.5, support_fraction = 0.0 -> score = 0.8 * 0.5 = 0.4
    assert score_partial == pytest.approx(0.4)
    # present_threshold=0.3, high_conf_threshold=0.8 -> linear interpolate
    assert conf_partial == pytest.approx((0.4 - 0.3) / (0.8 - 0.3))


def test_binary_required_rule():
    module = ModuleSpec(
        name="indole_like",
        required_kos={"K01667", "K00001"},
        rule="binary_required",
    )
    full = {"K01667", "K00001"}
    missing = {"K01667"}

    assert score_module(full, module) == pytest.approx(1.0)
    assert score_binary_required(full, module) == pytest.approx(1.0)
    assert score_module(missing, module) == pytest.approx(0.0)
    assert score_binary_required(missing, module) == pytest.approx(0.0)


def test_anchor_plus_support_rule():
    module = ModuleSpec(
        name="bai_like",
        required_kos={"K_anchor"},
        supporting_kos={"K_s1", "K_s2"},
        rule="anchor_plus_support",
        required_weight=0.7,
        supporting_weight=0.3,
    )
    anchor_and_support = {"K_anchor", "K_s1"}
    anchor_only = {"K_anchor"}
    support_only = {"K_s1"}

    score_anchor_support = score_module(anchor_and_support, module)
    # anchor_part = 1.0; supporting fraction = 1/2 => 0.5; score = 0.7*1 + 0.3*0.5 = 0.85
    assert score_anchor_support == pytest.approx(0.85)

    score_anchor_only = score_module(anchor_only, module)
    assert score_anchor_only == pytest.approx(0.7)

    score_support_only = score_module(support_only, module)
    assert score_support_only == pytest.approx(0.0)


def test_propionate_route_required_fraction_with_redundancy_groups():
    """Step-level required_fraction should require every AND step and at least one KO per OR-step."""
    module = ModuleSpec(
        name="SCFA_propionate_succinate_route",
        required_kos={"K11264"},  # decarboxylase
        redundancy_groups=[
            {"K01847", "K01848", "K01849"},  # mutase OR-step
            {"K22214", "K01026"},            # terminal OR-step
        ],
        rule="weighted_fraction",
        required_weight=1.0,
        supporting_weight=0.0,
    )
    ko_by_strain = {
        "complete": {"K11264", "K01847", "K22214"},
        "missing_terminal": {"K11264", "K01847"},
        "missing_mutase": {"K11264", "K22214"},
        "missing_required": {"K01847", "K22214"},
    }
    df = apply_scoring_with_confidence(ko_by_strain, [module])
    rf_col = f"{module.name}__required_fraction"
    assert df.loc["complete", rf_col] == pytest.approx(1.0)
    # Only 2 of 3 steps covered
    assert df.loc["missing_terminal", rf_col] == pytest.approx(2 / 3)
    assert df.loc["missing_mutase", rf_col] == pytest.approx(2 / 3)
    # Missing the required_kos step
    assert df.loc["missing_required", rf_col] == pytest.approx(1 / 3)
