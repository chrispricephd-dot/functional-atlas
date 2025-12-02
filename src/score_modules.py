"""
score_modules.py — UPDATED for Day 6–8
Adds simple redundancy handling and a confidence score.

Key ideas (beginner-friendly):
- Redundancy: sometimes multiple KOs do the same job (paralogs/isoenzymes).
  We group such KOs into "redundancy groups" so >1 hit in the same group
  doesn’t over-count independence.
- Confidence (0..1): rises with the number of independent evidence hits.
  confidence = 1 - exp(-alpha * independent_hits)   (alpha defaults to 0.7)
  If a rule’s requirement isn’t met (e.g., all_required missing a KO, or
  weighted_sum threshold not met), we gently halve the confidence.

YAML support (optional fields):
  scoring:
    rule: presence_any|all_required|weighted_sum
    weights: {Kxxxxx: 1.2, ...}        # optional (weighted_sum)
    threshold: 2.0                     # optional (weighted_sum)
    alpha: 0.7                         # optional (confidence growth rate)
    redundancy_groups:                 # optional (items in the same list are redundant)
      - ["K01667","KXXXXX"]
      - ["K00929","KYYYYY"]
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import Dict, List, Set, Optional
import math
import pandas as pd

@dataclass
class ModuleSpec:
    name: str
    ko: Set[str] = field(default_factory=set)
    rule: str = "presence_any"
    weights: Dict[str, float] = field(default_factory=dict)   # for weighted_sum
    threshold: Optional[float] = None                          # for weighted_sum (binary if set)
    alpha: float = 0.7                                         # confidence growth rate
    redundancy_groups: List[Set[str]] = field(default_factory=list)  # sets of redundant KOs

def score_presence_any(kos_in_strain: Set[str], module: ModuleSpec) -> int:
    return int(len(kos_in_strain.intersection(module.ko)) > 0)

def score_all_required(kos_in_strain: Set[str], module: ModuleSpec) -> int:
    return int(len(module.ko) > 0 and module.ko.issubset(kos_in_strain))

def score_weighted_sum(kos_in_strain: Set[str], module: ModuleSpec) -> float:
    total = 0.0
    for ko in kos_in_strain.intersection(module.ko):
        total += float(module.weights.get(ko, 1.0))
    if module.threshold is not None:
        return float(total >= module.threshold)
    return total

def independent_hits(kos_in_strain: Set[str], module: ModuleSpec) -> int:
    present = kos_in_strain.intersection(module.ko)
    if not module.redundancy_groups:
        return len(present)
    hits = 0
    for grp in module.redundancy_groups:
        if present.intersection(grp):
            hits += 1
    return hits

def compute_confidence(kos_in_strain: Set[str], module: ModuleSpec, score_value) -> float:
    ind = independent_hits(kos_in_strain, module)
    conf = 1.0 - math.exp(-module.alpha * ind)
    if module.rule == "all_required":
        if not module.ko.issubset(kos_in_strain):
            conf *= 0.5
    if module.rule == "weighted_sum" and module.threshold is not None:
        if float(score_value) < 1.0:   # thresholded returns 0/1
            conf *= 0.5
    return max(0.0, min(1.0, conf))

def apply_scoring_with_confidence(
    ko_by_strain: Dict[str, Set[str]],
    modules: List[ModuleSpec]
) -> pd.DataFrame:
    strains = sorted(ko_by_strain.keys())
    data = {"strain": strains}
    for m in modules:
        scores, confs = [], []
        for s in strains:
            kos = ko_by_strain[s]
            if m.rule == "presence_any":
                val = score_presence_any(kos, m)
            elif m.rule == "all_required":
                val = score_all_required(kos, m)
            elif m.rule == "weighted_sum":
                val = score_weighted_sum(kos, m)
            else:
                val = score_presence_any(kos, m)
            scores.append(val)
            confs.append(compute_confidence(kos, m, val))
        data[m.name] = scores
        data[m.name + "__confidence"] = confs
    return pd.DataFrame(data).set_index("strain")

# Backwards-compatible API (keeps existing scripts working)
def apply_scoring(ko_by_strain, modules):
    df = apply_scoring_with_confidence(ko_by_strain, modules)
    cols = [c for c in df.columns if not c.endswith("__confidence")]
    return df[cols]

def modules_from_yaml(cfg: dict) -> List[ModuleSpec]:
    modules = []
    for m in cfg.get("modules", []):
        name = m["name"]
        ko_list = set((m.get("evidence", {}).get("genes", {}).get("ko", []) or []))
        scoring = m.get("scoring", {}) or {}
        rule = scoring.get("rule", "presence_any")
        weights = scoring.get("weights", {}) or {}
        threshold = scoring.get("threshold", None)
        alpha = float(scoring.get("alpha", 0.7))
        rg = [set(grp) for grp in (scoring.get("redundancy_groups", []) or [])]
        modules.append(ModuleSpec(
            name=name, ko=ko_list, rule=rule, weights=weights,
            threshold=threshold, alpha=alpha, redundancy_groups=rg
        ))
    return modules
