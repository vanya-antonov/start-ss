# Analyze additional human genes

## Introduction

Repeat the GABARAP ortholog workflow for additional genes, starting with TUBAL3.

## Commands

Run from the repository root. Activate the project scripts environment first:

```sh
mamba activate start-ss-scripts
```

The first step writes the human row and supported nonhuman ortholog rows to
`01_TUBAL3_orthologs.tsv`; each following script reads the previous numbered
TSV. Ensembl release 116 canonical-transcript and cDNA tables must be available.

### Step 1. Retrieve NCBI orthologs

```sh
python work/2026/1201.new_genes/01_download_orthologs_from_ncbi.py TUBAL3
```

### Step 2. Add Ensembl canonical transcript annotations

```sh
python work/2026/1201.new_genes/02_add_canonical_transcripts.py TUBAL3
```

### Step 3. Retrieve transcripts and extract start-codon windows

```sh
python work/2026/1201.new_genes/03_extract_start_codon_sequences.py TUBAL3
```

### Step 4. Calculate minimum free energies

```sh
python work/2026/1201.new_genes/04_calculate_mfe.py TUBAL3
```

### Step 5. Estimate structure conservation

```sh
python work/2026/1201.new_genes/05_estimate_structure_conservation.py TUBAL3
```
