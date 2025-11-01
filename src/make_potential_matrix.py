#!/usr/bin/env python3
"""
make_potential_matrix.py
Turn per‑strain KO lists into a strain × module "potential" matrix using modules.yaml.

Definitions for beginners:
- KO (KEGG Orthology): a gene family identifier like "K01667". If a strain has a KO,
  we use it as evidence for functional "modules".
- Module: a human‑defined functional bucket (e.g., "SCFA_production") with rules that
  say which KOs count as evidence.
- presence_any rule: if a strain has ANY of the module's KOs, mark that module as 1 (present).

Run (demo): python src/make_potential_matrix.py --ko-dir data/ko --modules modules/modules.yaml --out outputs/potential_matrix.tsv
"""
import argparse, os, glob, yaml, pandas as pd

def load_ko_lists(ko_dir):
    rows = []
    for path in glob.glob(os.path.join(ko_dir, "*.tsv")):
        strain = os.path.basename(path).replace(".tsv","")
        with open(path) as fh:
            kos = [ln.strip() for ln in fh if ln.strip()]
        rows.append({"strain": strain, "KOs": set(kos)})
    return rows

def load_modules(mod_path):
    with open(mod_path) as fh:
        cfg = yaml.safe_load(fh)
    modules = cfg["modules"] if "modules" in cfg else cfg
    spec = []
    for m in modules:
        name = m["name"]
        kos = set(m.get("evidence",{}).get("genes",{}).get("ko",[]) or [])
        rule = m.get("scoring",{}).get("rule","presence_any")
        spec.append({"name": name, "kos": kos, "rule": rule})
    return spec

def score_presence_any(kos_in_strain, kos_for_module):
    return 1 if len(kos_in_strain.intersection(kos_for_module)) > 0 else 0

def build_matrix(ko_rows, module_spec):
    strains = [r["strain"] for r in ko_rows]
    data = { "strain": strains }
    for m in module_spec:
        col = []
        for r in ko_rows:
            if m["rule"] == "presence_any":
                col.append(score_presence_any(r["KOs"], m["kos"]))
            else:
                col.append(score_presence_any(r["KOs"], m["kos"]))
        data[m["name"]] = col
    df = pd.DataFrame(data).set_index("strain").sort_index()
    return df

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ko-dir", required=True, help="Folder containing per‑strain KO TSV files")
    ap.add_argument("--modules", required=True, help="modules.yaml file")
    ap.add_argument("--out", required=True, help="Output TSV path")
    args = ap.parse_args()

    ko_rows = load_ko_lists(args.ko_dir)
    assert len(ko_rows) > 0, "No KO lists found. Put TSVs in the ko-dir."
    modules = load_modules(args.modules)
    df = build_matrix(ko_rows, modules)

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    df.to_csv(args.out, sep="\t")
    print(f"Wrote {args.out} with shape {df.shape}.")
    print(df)

if __name__ == "__main__":
    main()
