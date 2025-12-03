# Adding new strains to the functional atlas

The canonical inputs are annotated GenBank/GBFF files placed under `data/genomes/`. Snakemake uses these files to derive protein FASTAs, run gutSMASH and eggNOG-mapper, build KO tables, and regenerate the genome module scores and final atlas.

## Checklist: adding a new strain from a GBFF file

To add `NEWSTRAIN_ID` (e.g. `bfragilis_GCA_000123456.1`):

1. Place the annotated genome at:

   ```text
   data/genomes/NEWSTRAIN_ID.gbff
   ```

2. Add the strain ID to `inputs.strain_ids` in `config/atlas.yaml`.

3. Add a metadata row to `data/strains.tsv` with:

   ```text
   strain_id    species_name    source_dataset
   NEWSTRAIN_ID Some_species    some_dataset_label
   ```

4. Rebuild the atlas:

   ```bash
   cd ~/Downloads/functional-atlas-starter
   micromamba activate atlas
   snakemake -s workflows/Snakefile --cores 4 results/strain_functional_matrix.tsv
   ```

   This will build:
   - proteins_from_gbff → `results/proteins/NEWSTRAIN_ID.faa`
   - gutSMASH → BGC features for NEWSTRAIN_ID
   - eggNOG-mapper → `results/eggnog/NEWSTRAIN_ID/...`
   - KO table → `data/ko/NEWSTRAIN_ID.tsv`
   - genome module scores → `results/genome_module_scores.tsv`
   - updated atlas → `results/strain_functional_matrix.tsv`

## Codex prompt for batch-adding strains

```
I want you to wire SEVERAL new strains into my functional atlas pipeline.

Assume that for each new strain below, I have already placed an annotated GenBank file at:

  data/genomes/{strain_id}.gbff

I will provide a table of new strains with 3 columns:
- strain_id
- species_name
- source_dataset

Example (replace with my real values):

strain_id                         species_name                    source_dataset
bfragilis_GCA_000123456.1        Bacteroides_fragilis            my_dataset_01
ecoli_GCA_000987654.2            Escherichia_coli_K12           my_dataset_01

Context:
- Repo: ~/Downloads/functional-atlas-starter
- Main config: config/atlas.yaml
- Strain metadata: data/strains.tsv
- Existing strains (for pattern) include:
  - aintestini_GCA_025144545.1
  - bovatus_GCA025146775
  - buniformis_GCA0251474851

GUARDRAILS:
- Only edit TWO files in this prompt:
  - config/atlas.yaml
  - data/strains.tsv
- Do NOT modify any other files.
- Do NOT run snakemake or micromamba here.
- Preserve existing formatting and comments as much as possible.
- Do NOT reorder existing strains; just append the new ones where appropriate.
- If any of the new strain_ids already appear in either file, SKIP that strain_id and report it, rather than duplicating it.

Tasks (step by step, show diffs at the end):

1. cd into the repo and confirm:

   cd ~/Downloads/functional-atlas-starter
   pwd

2. Edit config/atlas.yaml:

   - Find the section "inputs:" and the list "strain_ids:".
   - For each new strain_id from my table that is NOT already present, append it to the list, keeping the same YAML style and indentation.
   - Do not remove or reorder any existing entries.

3. Edit data/strains.tsv:

   - Confirm the header line is:

     strain_id<TAB>species_name<TAB>source_dataset

   - For each strain in my table:
     - If its strain_id is already present in the file, SKIP it and note it in a comment in your response.
     - Otherwise, append a new row at the end:

       strain_id<TAB>species_name<TAB>source_dataset

     using literal tabs between columns (no extra spaces).

4. Save both files.

5. Show me a unified diff of the changes:

   git diff config/atlas.yaml data/strains.tsv

6. Then stop. Do NOT run snakemake or micromamba in this prompt.
```
