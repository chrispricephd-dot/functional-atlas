# Day 3–5: scoring module + tests

New files:
- `src/score_modules.py` — reusable scoring functions: presence_any, all_required, weighted_sum.
- `tests/test_score_modules.py` — pytest-based unit tests.
- `src/make_potential_matrix.py` — updated to import and use `score_modules`.

## Install pytest in your environment
```
micromamba activate atlas
micromamba install -c conda-forge pytest -y
```

## Run unit tests
From the project root (the folder with `src/` and `tests/`):
```
pytest -q
```

## Run the workflow again
```
snakemake -s workflows/Snakefile --cores 2
```

## Using weighted_sum in modules.yaml (optional example)
Add a module like:
```yaml
  - name: Example_weighted_module
    description: "Demo of weighted_sum scoring"
    evidence:
      genes:
        ko: ["K01667","K00929"]
    scoring:
      rule: weighted_sum
      weights:
        K01667: 1.0
        K00929: 1.0
      threshold: 1.5   # require both → score 1; one alone → 0
```
