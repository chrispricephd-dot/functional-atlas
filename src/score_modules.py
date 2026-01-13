"""
Generic genome module scoring.

Supports the v0.1 genome module schema:
  id, label, category, version, description
  required_kos, supporting_kos
  scoring:
    rule: weighted_fraction | binary_required | anchor_plus_support
    required_weight, supporting_weight
    present_threshold, high_conf_threshold

Required_fraction (emitted as <module>__required_fraction) is computed at the
level of essential steps: each KO in required_kos is its own step (AND), and
each redundancy_group entry is treated as an OR-step where any KO satisfies it.

Backwards-compatible with the older "modules: [{name, evidence.genes.ko, scoring}]" shape.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Set

import pandas as pd

# Route-level aggregate definitions: map aggregated module id -> list of child route module ids
ROUTE_AGGREGATES: Dict[str, List[str]] = {
    "SCFA_butyrate_biosynthesis": [
        "SCFA_butyrate_acetylCoA",
        "SCFA_butyrate_lysine",
        "SCFA_butyrate_glutarate",
        "SCFA_butyrate_4Ab",
    ],
    "SCFA_acetate_biosynthesis": [
        "SCFA_acetate_acetylCoA_PtaAck",
        "SCFA_acetate_pyruvateOxidase",
        "SCFA_acetate_WoodLjungdahl",
    ],
    "SCFA_propionate_biosynthesis": [
        "SCFA_propionate_succinate_route",
        "SCFA_propionate_bacteroides_succinate_route",
        "SCFA_propionate_acrylate_route",
        "SCFA_propionate_propanediol_route",
    ],
    "Indole_AhR": [
        "Indole_IPA",
        "Indole_IAld_IAA",
        "Indole_tryptamine",
    ],
    "Bile_BSH_primary_deconjugation": [
        "Bile_BSH_primary_routeA",
    ],
    "Polyamine_spermidine_biosynthesis": [
        "Polyamine_spermidine_CAS",
        "Polyamine_spermidine_ADC",
        "Polyamine_spermidine_ODC",
    ],
    "Polyamine_putrescine_biosynthesis": [
        "Polyamine_putrescine_AGMAT",
        "Polyamine_putrescine_AGDI",
        "Polyamine_putrescine_ODC",
    ],
    "Bile_secondary_7deoxy_biosynthesis": [
        "Bile_secondary_7a_bai_routeA",
        "Bile_secondary_7b_bai_routeB",
    ],
    "Bile_secondary_UDCA_biosynthesis": [
        "Bile_secondary_UDCA_epimerization_routeC",
    ],
    "Histamine_biosynthesis": [
        "Histamine_biosynthesis_simple",
        "Histamine_biosynthesis_histArg_threeComponent_routeC",
    ],
    "TMA_biosynthesis": [
        "TMA_choline_CutC",
        "TMA_betaine_Grd",
        "TMA_carnitine_CntAB",
    ],
}

@dataclass
class ModuleSpec:
    name: str
    label: str = ""
    category: str = ""
    version: str = ""
    description: str = ""
    required_kos: Set[str] = field(default_factory=set)
    supporting_kos: Set[str] = field(default_factory=set)
    rule: str = "weighted_fraction"
    required_weight: float = 1.0
    supporting_weight: float = 0.0
    present_threshold: float = 0.5
    high_conf_threshold: float = 0.8
    # legacy scoring fields (kept for backwards compatibility)
    weights: Dict[str, float] = field(default_factory=dict)
    threshold: Optional[float] = None
    alpha: float = 0.7
    redundancy_groups: List[Set[str]] = field(default_factory=list)

    @property
    def all_kos(self) -> Set[str]:
        """Union of required+supporting KOs (legacy configs may only populate weights)."""
        all_kos = set(self.required_kos) | set(self.supporting_kos)
        if not all_kos and self.weights:
            all_kos = set(self.weights.keys())
        return all_kos

def apply_scoring_with_confidence(
    ko_by_strain: Dict[str, Set[str]],
    modules: List[ModuleSpec]
) -> pd.DataFrame:
    strains = sorted(ko_by_strain.keys())
    data = {"strain": strains}
    for m in modules:
        scores, confs, req_fracs = [], [], []
        for s in strains:
            kos = ko_by_strain[s]
            val = score_module(kos, m)
            scores.append(val)
            confs.append(compute_confidence(val, m.present_threshold, m.high_conf_threshold))
            req_fracs.append(compute_required_fraction_stepwise(kos, m))
        data[m.name] = scores
        data[f"{m.name}__confidence"] = confs
        data[f"{m.name}__required_fraction"] = req_fracs
    df = pd.DataFrame(data).set_index("strain")
    df = apply_route_aggregates(df, modules)
    return df

# Backwards-compatible API (keeps existing scripts working)
def apply_scoring(ko_by_strain, modules):
    df = apply_scoring_with_confidence(ko_by_strain, modules)
    cols = [c for c in df.columns if not c.endswith("__confidence")]
    return df[cols]

def modules_from_yaml(cfg: dict) -> List[ModuleSpec]:
    """Parse module definitions from either the new v0.1 schema or the legacy shape."""
    raw_modules: Iterable[dict]
    if isinstance(cfg, list):
        raw_modules = cfg
    else:
        raw_modules = cfg.get("modules", []) if cfg else []

    modules: List[ModuleSpec] = []
    for m in raw_modules:
        if not m:
            continue
        scoring = m.get("scoring", {}) or {}
        required_kos = set(m.get("required_kos", []) or [])
        supporting_kos = set(m.get("supporting_kos", []) or [])

        # Legacy fallback: modules: [{name, evidence.genes.ko, scoring}]
        if not required_kos and "evidence" in m:
            required_kos = set(m.get("evidence", {}).get("genes", {}).get("ko", []) or [])

        rule = scoring.get("rule", "weighted_fraction")
        present_threshold = float(scoring.get("present_threshold", 0.5))
        high_conf_threshold = float(scoring.get("high_conf_threshold", max(present_threshold, 0.8)))
        module_id = m.get("id") or m.get("name")
        if not module_id:
            raise ValueError(f"Module entry missing id/name: {m}")

        redundancy = (scoring.get("redundancy_groups", []) or []) + (m.get("redundancy_groups", []) or [])
        modules.append(ModuleSpec(
            name=module_id,
            label=m.get("label", module_id),
            category=m.get("category", ""),
            version=str(m.get("version", "")),
            description=m.get("description", ""),
            required_kos=required_kos,
            supporting_kos=supporting_kos,
            rule=rule,
            required_weight=float(scoring.get("required_weight", 1.0)),
            supporting_weight=float(scoring.get("supporting_weight", 0.0)),
            present_threshold=present_threshold,
            high_conf_threshold=high_conf_threshold,
            weights=scoring.get("weights", {}) or {},
            threshold=scoring.get("threshold", None),
            alpha=float(scoring.get("alpha", 0.7)),
            redundancy_groups=[set(grp) for grp in redundancy],
        ))
    return modules

# --- scoring helpers --------------------------------------------------------

def _fraction(numerator: int, denominator: int, default_if_empty: float = 1.0) -> float:
    if denominator == 0:
        return default_if_empty
    return numerator / float(denominator)


def score_weighted_fraction(kos_in_strain: Set[str], module: ModuleSpec) -> float:
    if not module.required_kos and not module.supporting_kos and not module.redundancy_groups:
        return 0.0
    req_frac = compute_required_fraction_stepwise(kos_in_strain, module)
    sup_hits = len(kos_in_strain.intersection(module.supporting_kos))
    sup_frac = sup_hits / max(1, len(module.supporting_kos))
    score = (module.required_weight * req_frac) + (module.supporting_weight * sup_frac)
    return min(1.0, score)


def score_binary_required(kos_in_strain: Set[str], module: ModuleSpec) -> float:
    if not module.required_kos:
        return 0.0
    return 1.0 if module.required_kos.issubset(kos_in_strain) else 0.0


def score_anchor_plus_support(kos_in_strain: Set[str], module: ModuleSpec) -> float:
    if not module.required_kos:
        return score_weighted_fraction(kos_in_strain, module)
    req_hits = len(kos_in_strain.intersection(module.required_kos))
    if req_hits == 0:
        return 0.0
    anchor_part = 1.0
    sup_frac = len(kos_in_strain.intersection(module.supporting_kos)) / max(1, len(module.supporting_kos))
    score = (module.required_weight * anchor_part) + (module.supporting_weight * sup_frac)
    return min(1.0, score)


def score_legacy(kos_in_strain: Set[str], module: ModuleSpec) -> float:
    if module.rule == "presence_any":
        return 1.0 if kos_in_strain.intersection(module.required_kos) else 0.0
    if module.rule == "all_required":
        return 1.0 if module.required_kos and module.required_kos.issubset(kos_in_strain) else 0.0
    if module.rule == "weighted_sum":
        total = 0.0
        for ko in kos_in_strain.intersection(set(module.weights.keys())):
            total += float(module.weights.get(ko, 1.0))
        if module.threshold is not None:
            return 1.0 if total >= module.threshold else 0.0
        return min(1.0, total)
    # default: presence_any
    return 1.0 if kos_in_strain.intersection(module.required_kos) else 0.0


def score_module(kos_in_strain: Set[str], module: ModuleSpec) -> float:
    """Return a 0..1 score for one strain × module."""
    if module.rule == "weighted_fraction":
        return score_weighted_fraction(kos_in_strain, module)
    if module.rule == "binary_required":
        return score_binary_required(kos_in_strain, module)
    if module.rule == "anchor_plus_support":
        return score_anchor_plus_support(kos_in_strain, module)
    # fall back to legacy rules
    return score_legacy(kos_in_strain, module)


def compute_confidence(score_value: float, present_threshold: float, high_conf_threshold: float) -> float:
    """Map a score to confidence using present/high_conf thresholds."""
    pt = float(present_threshold)
    hc = float(high_conf_threshold)
    if score_value <= pt:
        return 0.0
    if hc <= pt:
        return 1.0
    if score_value >= hc:
        return 1.0
    frac = (score_value - pt) / (hc - pt)
    return max(0.0, min(1.0, frac))


def compute_required_fraction_stepwise(kos_present: Set[str], module: ModuleSpec) -> float:
    """
    Fraction of essential steps covered: each required KO is its own step (AND);
    each redundancy_group is an OR-step where any KO satisfies the step.
    """
    steps: List[tuple[Set[str], float]] = []
    for ko in module.required_kos:
        weight = float(module.weights.get(ko, 1.0))
        steps.append(({ko}, weight))
    for grp in module.redundancy_groups:
        grp_set = set(grp)
        weight = max((float(module.weights.get(ko, 1.0)) for ko in grp_set), default=1.0)
        steps.append((grp_set, weight))
    if not steps:
        return 0.0
    total_weight = sum(w for _, w in steps)
    if total_weight <= 0:
        return 0.0
    covered = 0.0
    for step_kos, weight in steps:
        if kos_present.intersection(step_kos):
            covered += weight
    return covered / float(total_weight)


def apply_route_aggregates(df: pd.DataFrame, modules: List[ModuleSpec]) -> pd.DataFrame:
    """Override aggregated module outputs using route-level child modules."""
    if not ROUTE_AGGREGATES:
        return df
    modules_by_name = {m.name: m for m in modules}
    for agg_id, child_ids in ROUTE_AGGREGATES.items():
        # Ensure child columns exist; skip aggregation if missing.
        if not any(cid in df.columns for cid in child_ids):
            continue
        score_cols = [cid for cid in child_ids if cid in df.columns]
        req_cols = [f"{cid}__required_fraction" for cid in child_ids if f"{cid}__required_fraction" in df.columns]
        conf_cols = [f"{cid}__confidence" for cid in child_ids if f"{cid}__confidence" in df.columns]

        best_score = df[score_cols].max(axis=1, skipna=True).fillna(0.0) if score_cols else 0.0
        best_req = df[req_cols].max(axis=1, skipna=True).fillna(0.0) if req_cols else 0.0
        best_conf = df[conf_cols].max(axis=1, skipna=True).fillna(0.0) if conf_cols else 0.0

        present = (best_req >= 1.0).astype(int)
        df[agg_id] = best_score
        df[f"{agg_id}__required_fraction"] = best_req
        df[f"{agg_id}__confidence"] = best_conf
        df[f"{agg_id}_present"] = present
    return df
