#!/usr/bin/env python3
"""
Quick utilities to inspect the strain × functional module atlas.

Loads results/strain_functional_matrix.tsv, prints basic stats, lists columns by
prefix (gm__/mm__/im__/bgc_class__), and summarizes BGC class counts per strain.
Also writes the BGC summary to results/atlas_bgc_summary.tsv.
"""
from __future__ import annotations

import os
from pathlib import Path

import pandas as pd


ATLAS_PATH = Path("results/strain_functional_matrix.tsv")
OUT_BGC_SUMMARY = Path("results/atlas_bgc_summary.tsv")


def list_columns_by_prefix(df: pd.DataFrame, prefix: str) -> list[str]:
    """Return columns that start with the given prefix."""
    return [c for c in df.columns if c.startswith(prefix)]


def main() -> None:
    if not ATLAS_PATH.exists():
        raise FileNotFoundError(f"Atlas not found at {ATLAS_PATH}")

    df = pd.read_csv(ATLAS_PATH, sep="\t")
    n_strains, n_cols = df.shape
    print(f"Atlas: {n_strains} strains, {n_cols} columns\n")

    gm_cols = list_columns_by_prefix(df, "gm__")
    mm_cols = list_columns_by_prefix(df, "mm__")
    im_cols = list_columns_by_prefix(df, "im__")
    bgc_cols = list_columns_by_prefix(df, "bgc_class__")

    print("Genome module columns (gm__):")
    print(gm_cols or ["<none>"])
    print("\nMetabolite module columns (mm__):")
    print(mm_cols or ["<none>"])
    print("\nImmune module columns (im__):")
    print(im_cols or ["<none>"])
    print("\nBGC class columns (bgc_class__):")
    print(bgc_cols or ["<none>"])
    print()

    # Build tidy BGC summary (strain_id + all bgc_class__* columns).
    if bgc_cols:
        missing_id = "strain_id" not in df.columns
        if missing_id:
            raise ValueError("Atlas is missing required strain_id column.")
        bgc_summary = df[["strain_id"] + bgc_cols].copy()
    else:
        # No BGC columns present; provide just strain_id.
        bgc_summary = df[["strain_id"]].copy() if "strain_id" in df.columns else pd.DataFrame()

    print("BGC class summary (per strain):")
    print(bgc_summary.to_string(index=False))

    # Write summary to results/atlas_bgc_summary.tsv
    os.makedirs(OUT_BGC_SUMMARY.parent, exist_ok=True)
    bgc_summary.to_csv(OUT_BGC_SUMMARY, sep="\t", index=False)
    print(f"\nWrote BGC summary to {OUT_BGC_SUMMARY}")


if __name__ == "__main__":
    main()
