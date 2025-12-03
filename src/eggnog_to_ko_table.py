#!/usr/bin/env python

import argparse
import re
from pathlib import Path

import pandas as pd


KO_REGEX = re.compile(r"K\d{5}")


def parse_args():
    p = argparse.ArgumentParser(
        description="Extract unique KO IDs from an eggNOG-mapper .emapper.annotations/.tsv file."
    )
    p.add_argument(
        "--eggnog",
        required=True,
        help="Path to eggNOG-mapper annotations file (.emapper.annotations or .tsv)",
    )
    p.add_argument(
        "--strain",
        required=True,
        help="Strain ID (used only for logging; does not affect output format).",
    )
    p.add_argument(
        "--out",
        required=True,
        help="Output path for KO list (one K number per line, no header).",
    )
    return p.parse_args()


def find_ko_column(df: pd.DataFrame):
    """
    Try hard to find a KEGG / KO column in an emapper output table.
    Returns the column name or None if nothing looks like KEGG/KO.
    """
    # Common names across eggNOG-mapper versions
    preferred = [
        "KEGG_ko",
        "KEGG_KOs",
        "KEGG KO",
        "KO",
        "ko",
        "KEGG",
        "KEGG_Pathway",
    ]
    lower_map = {c.lower(): c for c in df.columns}

    # 1) Exact-ish matches first (case-insensitive)
    for name in preferred:
        if name in df.columns:
            return name
        if name.lower() in lower_map:
            return lower_map[name.lower()]

    # 2) Heuristic: any column whose name mentions KEGG or ends with 'ko'
    candidates = []
    for c in df.columns:
        lc = c.lower()
        if "kegg" in lc or lc == "ko" or lc.endswith("_ko") or lc.endswith("k_os"):
            candidates.append(c)

    if len(candidates) == 1:
        return candidates[0]
    elif len(candidates) > 1:
        # Prefer the shortest name (often the primary KO column)
        return sorted(candidates, key=len)[0]

    # Nothing obvious found
    return None


def extract_kos_from_series(s: pd.Series) -> set[str]:
    """Extract KO IDs from a pandas Series of strings."""
    kos: set[str] = set()
    for val in s.dropna().astype(str):
        for ko in KO_REGEX.findall(val):
            kos.add(ko)
    return kos


def main():
    args = parse_args()
    eggnog_path = Path(args.eggnog)
    out_path = Path(args.out)

    if not eggnog_path.exists():
        raise FileNotFoundError(f"eggNOG annotations not found: {eggnog_path}")

    # Read the emapper table; comment lines start with '#'
    df = pd.read_csv(
        eggnog_path,
        sep="\t",
        comment="#",
        dtype=str,
        low_memory=False,
    )

    if df.empty:
        raise ValueError(f"{eggnog_path} appears to be empty after parsing.")

    ko_col = find_ko_column(df)

    if ko_col is not None:
        print(f"[{args.strain}] Using KEGG/KO column: {ko_col}")
        kos = extract_kos_from_series(df[ko_col])
    else:
        # Fallback: scan *all* columns for Kxxxxx patterns
        print(
            f"[{args.strain}] No explicit KEGG/KO column found; "
            f"scanning all columns for Kxxxxx patterns."
        )
        kos: set[str] = set()
        for c in df.columns:
            kos.update(extract_kos_from_series(df[c]))

    kos = sorted(kos)

    print(
        f"[{args.strain}] Parsed {len(df)} rows, found {len(kos)} unique KO IDs."
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as fh:
        for ko in kos:
            fh.write(f"{ko}\n")

    print(f"[{args.strain}] Wrote KO list to {out_path}")


if __name__ == "__main__":
    main()
