#!/usr/bin/env python3
"""
Parse gutSMASH/antiSMASH JSON outputs into a tidy BGC table.

gutSMASH writes a summary JSON named <strain>.json (not regions.json) inside the
output directory. This script looks for:
  - results/gutsmash/<strain>/<strain>.json
  - results/gutsmash/<strain>_manual/<strain>.json   (manual runs fallback)

For each JSON, it extracts region features and writes a TSV with columns:
  strain_id, bgc_id, bgc_class, product_prediction, contig, start, end
"""
from __future__ import annotations

import argparse
import json
import os
import re
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports-dir", required=True, help="Base directory containing per-strain gutSMASH outputs")
    parser.add_argument("--strains", nargs="+", required=True, help="Strain IDs to parse")
    parser.add_argument("--out", required=True, help="Output TSV path")
    return parser.parse_args()


def parse_location(loc: str) -> tuple[int | None, int | None]:
    match = re.search(r"\[(\d+):(\d+)\]", loc or "")
    if match:
        return int(match.group(1)), int(match.group(2))
    return None, None


def parse_regions(json_path: Path, strain_id: str) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    if not json_path.exists():
        return rows
    with json_path.open() as fh:
        data = json.load(fh)
    for rec in data.get("records", []):
        contig = rec.get("id") or rec.get("name") or ""
        for feature in rec.get("features", []):
            if feature.get("type") != "region":
                continue
            quals = feature.get("qualifiers", {}) or {}
            region_number = (quals.get("region_number") or [""])[0]
            bgc_id = f"{contig}_region{region_number}" if region_number else contig or strain_id
            bgc_class = ",".join(quals.get("product", []) or [])
            product_prediction = ",".join(quals.get("product_prediction", [])) if "product_prediction" in quals else bgc_class
            start, end = parse_location(feature.get("location", ""))
            rows.append(
                {
                    "strain_id": strain_id,
                    "bgc_id": bgc_id,
                    "bgc_class": bgc_class,
                    "product_prediction": product_prediction,
                    "contig": contig,
                    "start": start,
                    "end": end,
                }
            )
    return rows


def main() -> None:
    args = parse_args()
    rows: List[Dict[str, Any]] = []
    reports_base = Path(args.reports_dir)
    for strain in args.strains:
        primary = reports_base / strain / f"{strain}.json"
        fallback = reports_base / f"{strain}_manual" / f"{strain}.json"
        rows.extend(parse_regions(primary if primary.exists() else fallback, strain))
    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    df.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out} with shape {df.shape}")


if __name__ == "__main__":
    main()
