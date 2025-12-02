#!/usr/bin/env python3
"""
Aggregate gutSMASH BGC annotations into per-strain class counts.
"""
from __future__ import annotations

import argparse
import os
from typing import Dict

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bgc-table", required=True, help="Tidy BGC table (results/genome_features/strain_bgcs.tsv)")
    parser.add_argument("--out", required=True, help="Output TSV path for class counts")
    return parser.parse_args()


def explode_classes(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, row in df.iterrows():
        classes = [c.strip() for c in (row.get("bgc_class") or "").split(",") if c.strip()]
        if not classes:
            continue
        for cls in classes:
            rows.append({"strain_id": row["strain_id"], "bgc_class": cls})
    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.bgc_table, sep="\t")
    if df.empty:
        counts = pd.DataFrame(columns=["strain_id"])
    else:
        exploded = explode_classes(df)
        if exploded.empty:
            counts = pd.DataFrame(sorted(df["strain_id"].unique()), columns=["strain_id"])
        else:
            counts = (
                exploded.groupby(["strain_id", "bgc_class"])
                .size()
                .unstack(fill_value=0)
                .add_prefix("bgc_class_")
                .reset_index()
            )
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    counts.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out} with shape {counts.shape}")


if __name__ == "__main__":
    main()
