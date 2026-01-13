#!/usr/bin/env python3
"""
make_potential_matrix.py — Day 6–8 aware
Reads per-strain KO lists + genome_modules.yaml (default: config/modules/genome_modules.yaml).
Writes both scores and <module>__confidence columns.
"""
import argparse, os, glob, yaml, pandas as pd
from score_modules import apply_scoring_with_confidence, modules_from_yaml

def load_ko_lists(ko_dir):
    rows = {}
    for path in glob.glob(os.path.join(ko_dir, "*.tsv")):
        strain = os.path.basename(path).replace(".tsv","")
        with open(path) as fh:
            kos = {ln.strip() for ln in fh if ln.strip()}
        rows[strain] = kos
    return rows

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ko-dir", required=True, help="Folder containing per-strain KO TSV files")
    ap.add_argument(
        "--modules",
        default="config/modules/genome_modules.yaml",
        help="Genome module YAML (default: config/modules/genome_modules.yaml)",
    )
    ap.add_argument("--strain-metadata", help="Optional strain metadata TSV to filter expected strain_ids")
    ap.add_argument("--out", required=True, help="Output TSV path")
    args = ap.parse_args()

    ko_by_strain = load_ko_lists(args.ko_dir)
    assert len(ko_by_strain) > 0, "No KO lists found. Put TSVs in the ko-dir."
    if args.strain_metadata:
        meta = pd.read_csv(args.strain_metadata, sep="\t")
        if "strain_id" not in meta.columns:
            raise ValueError("strain metadata must have a 'strain_id' column")
        expected = set(meta["strain_id"].astype(str))
        ko_by_strain = {k: v for k, v in ko_by_strain.items() if k in expected}

    with open(args.modules) as fh:
        cfg = yaml.safe_load(fh)
    modules = modules_from_yaml(cfg)

    df = apply_scoring_with_confidence(ko_by_strain, modules)
    # Drop dummy sim* strains as a safety net before casting.
    if "strain" in df.index.names or "strain" in df.columns:
        if "strain" in df.columns:
            df = df[~df["strain"].astype(str).str.match(r"^sim[0-9]+$")]
        else:
            df = df[~df.index.to_series().astype(str).str.match(r"^sim[0-9]+$")]

    # Standardize dtypes: scores/fractions/confidence as float, present flags as int.
    for col in df.columns:
        if col.endswith("_present"):
            df[col] = df[col].astype("int64")
        else:
            df[col] = df[col].astype("float64")
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    df.to_csv(args.out, sep="\t")
    print(f"Wrote {args.out} with shape {df.shape}.")
    print(df.head())

if __name__ == "__main__":
    main()
