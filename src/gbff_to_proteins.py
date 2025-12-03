#!/usr/bin/env python3
"""
Extract translated CDS proteins from an annotated GenBank (.gbff) genome.

Input:
    --in /path/to/strain.gbff   (annotated genome)
    --strain STRAIN_ID          (used in FASTA headers)
Output:
    --out results/proteins/strain.faa

Only depends on Biopython + stdlib. Each CDS with a translation qualifier is
written as a FASTA record. Header prioritizes locus_tag → protein_id → gene →
fallback {strain}_cds_{counter}.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
from typing import Optional

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--in", dest="inp", required=True, help="Input .gbff file")
    parser.add_argument("--out", required=True, help="Output protein FASTA (.faa)")
    parser.add_argument("--strain", required=True, help="Strain ID (used in headers)")
    return parser.parse_args()


def get_protein_id(feature) -> Optional[str]:
    """Pick a sensible identifier for the CDS feature."""
    quals = feature.qualifiers
    for key in ("locus_tag", "protein_id", "gene"):
        if key in quals and quals[key]:
            return str(quals[key][0])
    return None


def feature_translation(feature) -> Optional[str]:
    """Return translation string if present."""
    quals = feature.qualifiers
    if "translation" in quals and quals["translation"]:
        return str(quals["translation"][0])
    return None


def main() -> None:
    args = parse_args()
    inp = Path(args.inp)
    out = Path(args.out)
    strain = args.strain

    records = list(SeqIO.parse(inp, "genbank"))
    seq_records: list[SeqRecord] = []
    counter = 0
    for record in records:
        for feature in record.features:
            if feature.type != "CDS":
                continue
            seq = feature_translation(feature)
            if not seq:
                continue  # skip CDS without translation
            counter += 1
            pid = get_protein_id(feature) or f"{strain}_cds_{counter}"
            header = f"{pid}|{strain}"
            seq_records.append(SeqRecord(seq=Seq(seq), id=header, description=""))

    if not seq_records:
        raise ValueError(f"No translated CDS features found in {inp}")

    os.makedirs(out.parent, exist_ok=True)
    SeqIO.write(seq_records, out, "fasta")
    print(f"Wrote {len(seq_records)} proteins to {out}")


if __name__ == "__main__":
    main()
