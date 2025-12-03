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

## Adding new strains (from GenBank / GBFF)

The pipeline treats annotated GenBank files (`.gbff`) as the source of truth for each strain. From each GBFF, Snakemake will:

- extract protein FASTA (`results/proteins/{strain}.faa`)
- run gutSMASH to call biosynthetic gene clusters (BGCs)
- run eggNOG-mapper on proteins and convert outputs to KO tables
- recompute genome module scores and the full strain atlas

**To add one or more new strains:**

1. **Place GBFF files**

   For each new strain, put an annotated GenBank file at:

   ```
   data/genomes/{strain_id}.gbff
   ```

   The filename (before `.gbff`) is the `strain_id` used everywhere else.

2. **Register the strain IDs in config**

   Edit `config/atlas.yaml` and add each `strain_id` to:

   ```yaml
   inputs:
     strain_ids:
       - aintestini_GCA_025144545.1
       - bovatus_GCA025146775
       - buniformis_GCA0251474851
       - NEWSTRAIN_1
       - NEWSTRAIN_2
       # ...
   ```

3. **Add strain metadata**

   Append rows to `data/strains.tsv` (tab-separated):

   ```
   strain_id    species_name    source_dataset
   NEWSTRAIN_1  Some_species_1  my_dataset
   NEWSTRAIN_2  Some_species_2  my_dataset
   ```

4. **Rebuild the atlas**

   In the `atlas` environment:

   ```bash
   cd ~/Downloads/functional-atlas-starter
   micromamba activate atlas

   snakemake -s workflows/Snakefile --cores 4 results/strain_functional_matrix.tsv
   ```

   Snakemake will automatically run:

   - GBFF → proteins (`results/proteins/{strain}.faa`)
   - gutSMASH → BGC features
   - eggNOG-mapper → `results/eggnog/{strain}/...`
   - KO tables → `data/ko/{strain}.tsv`
   - genome module scores → `results/genome_module_scores.tsv`
   - updated atlas → `results/strain_functional_matrix.tsv`
