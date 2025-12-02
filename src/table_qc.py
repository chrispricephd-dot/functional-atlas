#!/usr/bin/env python3
import argparse, os, re, math, json
from typing import Dict, Any, List, Optional
import pandas as pd
import numpy as np
import yaml
import matplotlib.pyplot as plt

SUPPORTED_TYPES = {"string","number","integer","boolean","category","date"}

def parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="in_path", required=True, help="Input CSV path")
    ap.add_argument("--out", dest="out_dir", required=True, help="Output folder")
    ap.add_argument("--schema", dest="schema_path", default=None, help="Optional YAML schema path")
    ap.add_argument("--sep", dest="sep", default=",", help="Delimiter for the table (default: comma)")
    return ap.parse_args()

def load_table(path: str, sep: str = ",") -> pd.DataFrame:
    df = pd.read_csv(path, sep=sep)
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].astype(str).str.strip()
    return df

def infer_types(df: pd.DataFrame) -> Dict[str,str]:
    types = {}
    for c in df.columns:
        s = df[c]
        s_num = pd.to_numeric(s, errors="coerce")
        if s_num.isna().mean() <= 0.1:
            s_non_na = s_num.dropna()
            if len(s_non_na) and np.all(np.isfinite(s_non_na)) and np.all(np.equal(np.mod(s_non_na,1),0)):
                types[c] = "integer"
            else:
                types[c] = "number"
            continue
        s_dt = pd.to_datetime(s, errors="coerce", infer_datetime_format=True)
        if s_dt.notna().mean() >= 0.9:
            types[c] = "date"
            continue
        low = set(str(x).strip().lower() for x in s.dropna().unique())
        if low.issubset({"true","false","0","1","yes","no","y","n"}):
            types[c] = "boolean"
            continue
        if s.nunique(dropna=True) <= max(10, int(0.05*len(s))):
            types[c] = "category"
            continue
        types[c] = "string"
    return types

def validate_schema(df: pd.DataFrame, schema: Dict[str,Any], inferred: Dict[str,str]) -> List[Dict[str,Any]]:
    rows = []
    cols = schema.get("columns", {})
    for name, rules in cols.items():
        present = name in df.columns
        status = "OK"
        notes = []
        if not present:
            rows.append({"column": name, "rule": "present", "status": "MISSING_COLUMN", "details": "not found"})
            continue
        s = df[name]
        expected = rules.get("type")
        if expected and expected in SUPPORTED_TYPES:
            if expected != inferred.get(name):
                notes.append(f"type mismatch: expected {expected}, inferred {inferred.get(name)}")
        if rules.get("required", False):
            na_pct = s.isna().mean()
            if na_pct > 0:
                notes.append(f"{na_pct:.1%} missing values (required)")
        if rules.get("unique", False):
            dups = s.duplicated().sum()
            if dups > 0:
                notes.append(f"{dups} duplicate values (unique required)")
        allowed = rules.get("allowed")
        if allowed:
            invalid = s.dropna()[~s.dropna().isin(allowed)]
            if len(invalid) > 0:
                notes.append(f"{len(invalid)} values not in allowed set")
        vmin = rules.get("min", None)
        vmax = rules.get("max", None)
        if inferred.get(name) in {"number","integer"}:
            s_num = pd.to_numeric(s, errors="coerce")
            if vmin is not None and (s_num < vmin).sum() > 0:
                notes.append(f"{(s_num < vmin).sum()} values < min {vmin}")
            if vmax is not None and (s_num > vmax).sum() > 0:
                notes.append(f"{(s_num > vmax).sum()} values > max {vmax}")
        if notes:
            status = "ISSUES"
        rows.append({"column": name, "rule": "schema", "status": status, "details": "; ".join(notes) if notes else ""})
    return rows

def missingness(df: pd.DataFrame) -> pd.DataFrame:
    return df.isna().mean().rename("missing_pct").reset_index().rename(columns={"index":"column"})

def types_table(inferred: Dict[str,str]) -> pd.DataFrame:
    return pd.DataFrame([{"column": k, "inferred_type": v} for k,v in inferred.items()]).sort_values("column")

def outliers_z(df: pd.DataFrame, inferred: Dict[str,str]) -> pd.DataFrame:
    rows = []
    for c, t in inferred.items():
        if t in {"number","integer"}:
            s = pd.to_numeric(df[c], errors="coerce")
            mu = s.mean()
            sd = s.std(ddof=1)
            if sd and not np.isnan(sd) and sd > 0:
                z = (s - mu) / sd
                flagged = z.abs() > 3
                for idx, is_out in flagged.items():
                    if is_out and not np.isnan(s.iloc[idx]):
                        rows.append({"column": c, "row": int(idx), "value": float(s.iloc[idx]), "z": float(z.iloc[idx])})
    return pd.DataFrame(rows)

def plot_numeric(df: pd.DataFrame, out_dir: str, inferred: Dict[str,str]):
    os.makedirs(out_dir, exist_ok=True)
    for c, t in inferred.items():
        if t in {"number","integer"}:
            s = pd.to_numeric(df[c], errors="coerce").dropna()
            if len(s) == 0:
                continue
            plt.figure()
            plt.hist(s, bins=20)
            plt.xlabel(c); plt.ylabel("count"); plt.title(f"Histogram: {c}")
            plt.tight_layout()
            plt.savefig(os.path.join(out_dir, f"hist_{c}.png"), dpi=120)
            plt.close()

def plot_categorical(df: pd.DataFrame, out_dir: str, inferred: Dict[str,str]):
    os.makedirs(out_dir, exist_ok=True)
    for c, t in inferred.items():
        if t in {"category","boolean","string"}:
            s = df[c].fillna("NA")
            counts = s.value_counts().head(30)
            plt.figure()
            counts.plot(kind="bar")
            plt.xlabel(c); plt.ylabel("count"); plt.title(f"Top categories: {c}")
            plt.tight_layout()
            plt.savefig(os.path.join(out_dir, f"bar_{c}.png"), dpi=120)
            plt.close()

def main():
    ap = parse_args()
    os.makedirs(ap.out_dir, exist_ok=True)
    plots_dir = os.path.join(ap.out_dir, "plots")
    df = load_table(ap.in_path, ap.sep)
    inferred = infer_types(df)
    miss = missingness(df)
    types_df = types_table(inferred)
    outliers = outliers_z(df, inferred)
    schema_rows = []
    if ap.schema_path and os.path.exists(ap.schema_path):
        with open(ap.schema_path) as fh:
            schema = yaml.safe_load(fh) or {}
        schema_rows = validate_schema(df, schema, inferred)
    miss.to_csv(os.path.join(ap.out_dir, "missingness.tsv"), sep="\t", index=False)
    types_df.to_csv(os.path.join(ap.out_dir, "types.tsv"), sep="\t", index=False)
    outliers.to_csv(os.path.join(ap.out_dir, "numeric_outliers.tsv"), sep="\t", index=False)
    summary_rows = [
        {"metric":"n_rows","value": len(df)},
        {"metric":"n_cols","value": len(df.columns)},
        {"metric":"n_missing_cells","value": int(df.isna().sum().sum())},
    ]
    for r in schema_rows:
        summary_rows.append({"metric": f"schema::{r['column']}", "value": f"{r['status']} ({r.get('details','')})"})
    pd.DataFrame(summary_rows).to_csv(os.path.join(ap.out_dir, "summary.tsv"), sep="\t", index=False)
    plot_numeric(df, plots_dir, inferred)
    plot_categorical(df, plots_dir, inferred)
    print(f"Wrote QC outputs to {ap.out_dir}")
    print(f"- summary.tsv, missingness.tsv, types.tsv, numeric_outliers.tsv")
    print(f"- plots/ (hist_*.png for numeric, bar_*.png for categorical)")

if __name__ == "__main__":
    main()
