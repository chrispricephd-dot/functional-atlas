#!/usr/bin/env python3
"""
Summarize gutSMASH/antiSMASH region calls into strain-level BGC class counts.

Input (TSV via --strain-bgcs):
    - Must include `strain_id`
    - Must include a region identifier column (bgc_id/region_id/region)
    - Should include a BGC class/product column (bgc_class/product/product_prediction/most_consistent)

Output (TSV via --out):
    One row per strain_id with columns:
        strain_id
        bgc_class__total_regions          # number of distinct regions
        bgc_class__<class_name>           # count of regions per BGC class
"""
from __future__ import annotations

import argparse
import os
from typing import Iterable

import pandas as pd

REGION_ID_CANDIDATES = ("region_id", "bgc_id", "region", "region_name")
CLASS_COL_CANDIDATES = ("bgc_class", "product", "product_prediction", "most_consistent", "class", "class_label")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strain-bgcs", required=True, help="Region-level BGC annotations TSV (e.g. results/genome_features/strain_bgcs.tsv)")
    parser.add_argument("--out", required=True, help="Output TSV path for strain-level BGC class counts")
    return parser.parse_args()


def select_column(columns: Iterable[str], candidates: Iterable[str], label: str) -> str:
    """Return the first candidate column present; raise if none found."""
    for candidate in candidates:
        if candidate in columns:
            return candidate
    raise ValueError(f"Could not find a {label} column; looked for {', '.join(candidates)}")


def normalize_str_column(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip()


def explode_classes(df: pd.DataFrame, class_col: str) -> pd.DataFrame:
    rows = []
    for _, row in df.iterrows():
        raw_value = str(row.get(class_col) or "")
        classes = [c.strip() for c in raw_value.split(",") if c.strip()]
        if not classes:
            continue
        for cls in classes:
            rows.append({"strain_id": row["strain_id"], "bgc_class": cls})
    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.strain_bgcs, sep="\t")

    if "strain_id" not in df.columns:
        raise ValueError("Input BGC table must contain a 'strain_id' column.")

    if df.empty:
        result = pd.DataFrame(columns=["strain_id", "bgc_class__total_regions"])
        n_regions = 0
        n_classes = 0
    else:
        if not any(c in df.columns for c in REGION_ID_CANDIDATES):
            raise ValueError(f"Input BGC table missing region identifier; expected one of: {', '.join(REGION_ID_CANDIDATES)}")
        if not any(c in df.columns for c in CLASS_COL_CANDIDATES):
            raise ValueError(f"Input BGC table missing BGC class annotation; expected one of: {', '.join(CLASS_COL_CANDIDATES)}")

        region_col = select_column(df.columns, REGION_ID_CANDIDATES, "region identifier (region_id/bgc_id)")
        class_col = select_column(df.columns, CLASS_COL_CANDIDATES, "BGC class")

        df["strain_id"] = normalize_str_column(df["strain_id"])
        df[region_col] = normalize_str_column(df[region_col])

        total_regions = (
            df.groupby("strain_id")[region_col]
            .nunique()
            .rename("bgc_class__total_regions")
            .reset_index()
        )
        n_regions = df[region_col].nunique()

        exploded = explode_classes(df, class_col)
        if exploded.empty:
            class_counts = pd.DataFrame(columns=["strain_id"])
            n_classes = 0
        else:
            class_counts = (
                exploded.groupby(["strain_id", "bgc_class"])
                .size()
                .unstack(fill_value=0)
                .add_prefix("bgc_class__")
                .reset_index()
            )
            n_classes = exploded["bgc_class"].nunique()

        result = pd.merge(total_regions, class_counts, on="strain_id", how="left").fillna(0)
        numeric_cols = [c for c in result.columns if c != "strain_id"]
        result[numeric_cols] = result[numeric_cols].astype(int)

    # Order columns: strain_id, bgc_class__total_regions, then alphabetized bgc_class__*
    class_cols = sorted([c for c in result.columns if c.startswith("bgc_class__") and c != "bgc_class__total_regions"])
    ordered_cols = ["strain_id", "bgc_class__total_regions"] + class_cols
    result = result[ordered_cols]

    if not result["strain_id"].is_unique:
        raise ValueError("Output strain_id values are not unique after aggregation.")

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    result.to_csv(args.out, sep="\t", index=False)
    print(
        f"[build_strain_bgc_class_counts] {result.shape[0]} strains, "
        f"{n_regions} total regions, {n_classes} BGC classes -> {args.out}"
    )


if __name__ == "__main__":
    main()
