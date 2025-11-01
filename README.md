# Functional Atlas — Starter Repo

This is a minimal scaffold to begin Day 1–2 of the two‑week plan:

- `envs/atlas.yml` — Python environment (for conda/mamba/micromamba).
- `workflows/Snakefile` — Snakemake workflow with a tiny toy demo you can run immediately.
- `modules/modules.yaml` — Draft "module dictionary" (stubbed) used by the scoring script.
- `src/make_potential_matrix.py` — Small script that converts per‑strain KO lists to a strain×module matrix.
- `data/ko/` — Place per‑strain KO lists here (TSV). The demo will generate two toy strains automatically.
- `outputs/` — Results end up here.

## Quickstart

1) Create the environment:
```bash
micromamba create -f envs/atlas.yml -n atlas
micromamba activate atlas
```

2) Run the tiny demo (creates toy inputs → potential matrix):
```bash
snakemake -s workflows/Snakefile --cores 2
```

3) Inspect the output:
- `outputs/potential_matrix.tsv`
