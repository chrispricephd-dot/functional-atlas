#!/usr/bin/env python3
"""
aggregate_signal_modules.py

# YAML example:
# modules:
#   scfa:
#     features: ["acetate", "propionate", "butyrate"]
#   indole:
#     features: ["indole", "indole-3-acetate"]

Generic helper that turns a tidy `id × feature × value` table into module-level
scores defined via YAML. Works for metabolomics, immune readouts, or any other
modality as long as the required columns exist.
"""
from __future__ import annotations

import argparse
import os
from dataclasses import dataclass
from typing import Dict, Iterable, List, Mapping

import pandas as pd
import yaml


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Aggregate per-feature signals into module scores.")
    parser.add_argument("--table", required=True, help="Input TSV with tidy rows (id, feature, value).")
    parser.add_argument("--modules", required=True, help="YAML file describing modules → feature lists.")
    parser.add_argument("--id-column", required=True, help="Column containing the ID (e.g., strain_id).")
    parser.add_argument("--feature-column", required=True, help="Column containing feature names.")
    parser.add_argument("--value-column", required=True, help="Column containing numeric values.")
    parser.add_argument("--out", required=True, help="Output TSV path.")
    return parser.parse_args()


@dataclass
class ModuleSpec:
    name: str
    features: List[str]
    agg: str = "mean"


def _features_from_entry(entry: Mapping) -> List[str]:
    for key in ("features", "metabolites", "readouts"):
        feats = entry.get(key)
        if feats:
            return [str(f) for f in feats]
    return []


def load_modules(path: str) -> List[ModuleSpec]:
    """Return module specs extracted from YAML (supports mapping or list)."""
    with open(path) as fh:
        data = yaml.safe_load(fh) or {}
    mods = data.get("modules") or {}
    specs: List[ModuleSpec] = []
    if isinstance(mods, Mapping):
        for name, entry in mods.items():
            entry = entry or {}
            features = _features_from_entry(entry)
            specs.append(ModuleSpec(name=str(name), features=features, agg=str(entry.get("aggregation", "mean"))))
        return specs
    if isinstance(mods, list):
        for entry in mods:
            if not entry:
                continue
            name = entry.get("name")
            if not name:
                continue
            features = _features_from_entry(entry)
            specs.append(ModuleSpec(name=str(name), features=features, agg=str(entry.get("aggregation", "mean"))))
        return specs
    raise ValueError("modules must be a mapping or list of module definitions")


def aggregate_modules(
    table: pd.DataFrame,
    modules: Iterable[ModuleSpec],
    id_col: str,
    feature_col: str,
    value_col: str,
) -> pd.DataFrame:
    """Pivot the tidy table into module scores by averaging feature values per ID."""
    result = pd.DataFrame({id_col: sorted(table[id_col].astype(str).str.strip().unique())})
    numeric_values = pd.to_numeric(table[value_col], errors="coerce")
    table = table.assign(**{value_col: numeric_values})
    for module in modules:
        if not module.features:
            continue
        if module.agg.lower() != "mean":
            raise ValueError(f"Unsupported aggregation method '{module.agg}' for module {module.name}")
        subset = table[table[feature_col].isin(module.features)]
        if subset.empty:
            continue
        module_scores = subset.groupby(id_col)[value_col].mean().rename(module.name).reset_index()
        result = result.merge(module_scores, on=id_col, how="left")
    return result


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.table, sep="\t")
    required_cols = {args.id_column, args.feature_column, args.value_column}
    missing = required_cols - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")
    modules = load_modules(args.modules)
    if not modules:
        raise ValueError(f"No modules found in {args.modules}")
    output = aggregate_modules(df, modules, args.id_column, args.feature_column, args.value_column)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    output.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out} with shape {output.shape}")


if __name__ == "__main__":
    main()
