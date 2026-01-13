#!/usr/bin/env python3
"""
export_module_docs.py

Utility to render the genome module dictionary (config/modules/genome_modules.yaml)
into a tab-delimited documentation table. This is helpful for sharing a human-
readable summary of module IDs, labels, categories, and KO evidence without
running the full scoring pipeline.
"""
from __future__ import annotations

import argparse
import csv
from typing import List

from score_modules import ModuleSpec, modules_from_yaml
import yaml


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Export module definitions to TSV.")
    ap.add_argument(
        "--modules",
        default="config/modules/genome_modules.yaml",
        help="Path to genome_modules.yaml (default: config/modules/genome_modules.yaml)",
    )
    ap.add_argument(
        "--out",
        default="results/genome_module_docs.tsv",
        help="Output TSV path (default: results/genome_module_docs.tsv)",
    )
    return ap.parse_args()


def load_modules(path: str) -> List[ModuleSpec]:
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    return modules_from_yaml(cfg)


def modules_to_rows(modules: List[ModuleSpec]) -> List[List[str]]:
    rows: List[List[str]] = []
    for m in modules:
        rows.append([
            m.name,
            m.label,
            m.category,
            m.version,
            m.description,
            ";".join(sorted(m.required_kos)),
            ";".join(sorted(m.supporting_kos)),
            m.rule,
            f"{m.required_weight}",
            f"{m.supporting_weight}",
            f"{m.present_threshold}",
            f"{m.high_conf_threshold}",
        ])
    return rows


def write_tsv(path: str, rows: List[List[str]]) -> None:
    header = [
        "module_id",
        "label",
        "category",
        "version",
        "description",
        "required_kos",
        "supporting_kos",
        "rule",
        "required_weight",
        "supporting_weight",
        "present_threshold",
        "high_conf_threshold",
    ]
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    args = parse_args()
    modules = load_modules(args.modules)
    rows = modules_to_rows(modules)
    write_tsv(args.out, rows)
    print(f"[export_module_docs] Wrote {len(rows)} modules to {args.out}")


if __name__ == "__main__":
    main()
