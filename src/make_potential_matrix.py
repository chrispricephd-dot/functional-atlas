#!/usr/bin/env python3
"""
make_potential_matrix.py — Day 6–8 aware
Reads per-strain KO lists + modules.yaml.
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
    ap.add_argument("--modules", required=True, help="modules.yaml file")
    ap.add_argument("--out", required=True, help="Output TSV path")
    args = ap.parse_args()

    ko_by_strain = load_ko_lists(args.ko_dir)
    assert len(ko_by_strain) > 0, "No KO lists found. Put TSVs in the ko-dir."

    with open(args.modules) as fh:
        cfg = yaml.safe_load(fh)
    modules = modules_from_yaml(cfg)

    df = apply_scoring_with_confidence(ko_by_strain, modules)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    df.to_csv(args.out, sep="\t")
    print(f"Wrote {args.out} with shape {df.shape}.")
    print(df.head())

if __name__ == "__main__":
    main()
