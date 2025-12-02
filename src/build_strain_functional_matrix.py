#!/usr/bin/env python3
"""
Combine per-modality module tables into a single strain × functional module matrix.

Each input table must contain a `strain` or `strain_id` column plus 1+ module columns.
Columns that collide between inputs automatically receive a `<label>__` prefix so the
final matrix preserves all signals.
"""
from __future__ import annotations
import argparse
import os
from typing import Dict, List, Tuple

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", required=True, help="Genome module table (TSV)")
    parser.add_argument("--metabolite", help="Metabolite module table (TSV)")
    parser.add_argument("--immune", help="Immune module table (TSV)")
    parser.add_argument("--bgc", help="GutSMASH-derived BGC table (TSV)")
    parser.add_argument("--bgc-class", help="GutSMASH class counts table (TSV)")
    parser.add_argument("--out", required=True, help="Output TSV path")
    return parser.parse_args()


def load_table(path: str, label: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    if "strain_id" not in df.columns:
        if "strain" in df.columns:
            df = df.rename(columns={"strain": "strain_id"})
        else:
            # assume the first column is the identifier (how make_potential_matrix writes files)
            df = df.rename(columns={df.columns[0]: "strain_id"})
    df["strain_id"] = df["strain_id"].astype(str).str.strip()
    missing_id = df["strain_id"].eq("").sum()
    if missing_id:
        raise ValueError(f"{label} table {path} has {missing_id} empty strain_id values.")
    return df


def merge_tables(tables: List[Tuple[str, pd.DataFrame]]) -> pd.DataFrame:
    if not tables:
        raise ValueError("No input tables were provided.")
    merged = tables[0][1]
    for label, df in tables[1:]:
        overlap = (set(merged.columns) & set(df.columns)) - {"strain_id"}
        if overlap:
            df = df.rename(columns={c: f"{label}__{c}" for c in overlap})
        merged = pd.merge(merged, df, on="strain_id", how="outer")
    merged = merged.sort_values("strain_id")
    cols = ["strain_id"] + [c for c in merged.columns if c != "strain_id"]
    return merged[cols]


def main():
    args = parse_args()
    tables: List[Tuple[str, pd.DataFrame]] = []
    tables.append(("genome", load_table(args.genome, "genome")))
    if args.metabolite:
        tables.append(("metabolite", load_table(args.metabolite, "metabolite")))
    if args.immune:
        tables.append(("immune", load_table(args.immune, "immune")))
    if args.bgc:
        tables.append(("bgc", load_table(args.bgc, "bgc")))
    if args.bgc_class:
        tables.append(("bgc_class", load_table(args.bgc_class, "bgc_class")))
    merged = merge_tables(tables)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    merged.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out} with shape {merged.shape}")


if __name__ == "__main__":
    main()
