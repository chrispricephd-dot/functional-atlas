#!/usr/bin/env python3
"""
Build a single strain × functional module matrix with one row per strain.

The matrix is assembled by left-joining optional modality tables onto a required
strain metadata backbone. Column prefixes enforce non-overlapping namespaces:
    - Genome modules: gm__
    - Metabolite modules: mm__
    - Immune modules: im__
    - BGC class counts: already prefixed (bgc_class__)

Inputs (TSV):
    --strain-metadata (required): one row per strain_id; metadata columns kept raw
    --genome-modules: module scores, columns renamed with gm__*
    --metabolite-modules: optional scores, columns renamed with mm__*
    --immune-modules: optional scores, columns renamed with im__*
    --bgc-class-counts: optional strain-level BGC class counts (already prefixed)

Output (TSV):
    One row per strain with columns ordered as:
        strain_id, metadata cols, gm__*, mm__*, im__*, bgc_class__*
"""
from __future__ import annotations

import argparse
import os
from typing import Dict, Iterable, List, Optional

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strain-metadata", required=True, help="Strain metadata TSV with one row per strain_id")
    parser.add_argument("--genome-modules", required=False, help="Genome module scores TSV (will be prefixed gm__)")
    parser.add_argument("--metabolite-modules", required=False, help="Metabolite module scores TSV (prefixed mm__)")
    parser.add_argument("--immune-modules", required=False, help="Immune module scores TSV (prefixed im__)")
    parser.add_argument("--bgc-class-counts", required=False, help="Strain-level BGC class counts TSV (already bgc_class__ prefixed)")
    parser.add_argument("--out", required=True, help="Output TSV path")
    return parser.parse_args()


def normalize_strain_ids(df: pd.DataFrame, label: str) -> pd.DataFrame:
    if "strain_id" not in df.columns:
        if "strain" in df.columns:
            df = df.rename(columns={"strain": "strain_id"})
        else:
            df = df.rename(columns={df.columns[0]: "strain_id"})
    df["strain_id"] = df["strain_id"].astype(str).str.strip()
    missing = df["strain_id"].eq("").sum()
    if missing:
        raise ValueError(f"{label} table has {missing} empty strain_id values.")
    if not df["strain_id"].is_unique:
        raise ValueError(f"{label} table contains duplicate strain_id values.")
    df = df.drop_duplicates(subset=["strain_id"])
    return df


def load_table(path: str, label: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    return normalize_strain_ids(df, label)


def maybe_load_prefixed_table(path: Optional[str], label: str, prefix: str) -> Optional[pd.DataFrame]:
    if not path or not os.path.exists(path):
        return None
    df = load_table(path, label)
    feature_cols = [c for c in df.columns if c != "strain_id"]
    df = df.rename(columns={c: f"{prefix}{c}" for c in feature_cols})
    return df.set_index("strain_id")


def maybe_load_bgc_counts(path: Optional[str]) -> Optional[pd.DataFrame]:
    if not path or not os.path.exists(path):
        return None
    df = load_table(path, "bgc_class_counts")
    return df.set_index("strain_id")


def order_columns(df: pd.DataFrame, metadata_cols: Iterable[str]) -> List[str]:
    gm_cols = sorted([c for c in df.columns if c.startswith("gm__")])
    mm_cols = sorted([c for c in df.columns if c.startswith("mm__")])
    im_cols = sorted([c for c in df.columns if c.startswith("im__")])
    bgc_cols = sorted([c for c in df.columns if c.startswith("bgc_class__")])
    return ["strain_id"] + list(metadata_cols) + gm_cols + mm_cols + im_cols + bgc_cols


def main():
    args = parse_args()
    metadata = load_table(args.strain_metadata, "metadata").set_index("strain_id")
    if not metadata.index.is_unique:
        raise ValueError("Metadata strain_id values must be unique.")

    genome_df = maybe_load_prefixed_table(args.genome_modules, "genome modules", "gm__")
    metabolite_df = maybe_load_prefixed_table(args.metabolite_modules, "metabolite modules", "mm__")
    immune_df = maybe_load_prefixed_table(args.immune_modules, "immune modules", "im__")
    bgc_df = maybe_load_bgc_counts(args.bgc_class_counts)

    merged = metadata
    for table in (genome_df, metabolite_df, immune_df, bgc_df):
        if table is not None:
            merged = merged.join(table, how="left")
            if not merged.index.is_unique:
                raise ValueError("Join introduced duplicate strain_id values; check input tables for duplicates.")

    merged = merged.reset_index()
    metadata_cols = [c for c in merged.columns if c not in {"strain_id"} and not c.startswith(("gm__", "mm__", "im__", "bgc_class__"))]
    ordered_cols = order_columns(merged, metadata_cols)
    merged = merged.reindex(columns=ordered_cols)

    if merged.shape[0] != metadata.shape[0]:
        raise ValueError("Output row count does not match metadata strains; join likely misbehaved.")

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    merged.to_csv(args.out, sep="\t", index=False)
    print(f"[build_strain_functional_matrix] {merged.shape[0]} strains, {merged.shape[1]} columns -> {args.out}")


if __name__ == "__main__":
    main()
