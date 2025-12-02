#!/usr/bin/env python3
"""
simulate_matrix.py — create synthetic KO presence/absence for N strains.
Usage:
  python src/simulate_matrix.py --n 6 --ko K1 K2 K3 K4 --out data/ko --p 0.5
"""
import random, argparse, os

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=5, help="number of strains")
    ap.add_argument("--ko", nargs="+", required=True, help="KO names to distribute randomly")
    ap.add_argument("--out", default="data/ko", help="output folder for per-strain TSVs")
    ap.add_argument("--p", type=float, default=0.5, help="probability any KO is present in a strain")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    for i in range(args.n):
        strain = f"sim{i+1}"
        present = [k for k in args.ko if random.random() < args.p]
        with open(os.path.join(args.out, f"{strain}.tsv"), "w") as f:
            for k in present:
                f.write(k + "\n")
    print(f"Wrote {args.n} synthetic strains to {args.out}")

if __name__ == "__main__":
    main()
