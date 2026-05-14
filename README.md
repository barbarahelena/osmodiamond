# osmodiamond

A small pipeline for building a curated [DIAMOND](https://github.com/bbuchfink/diamond) protein database of bacterial osmoadaptation gene families.

## Overview

The pipeline fetches reference protein sequences from UniProt for key osmoadaptation genes, clusters them to remove redundancy with CD-HIT, and builds a DIAMOND database ready for use in metagenomic / proteomic searches.

```
fetch_osmo_refs.py          # 1. Fetch sequences from UniProt → osmo_refs_raw.faa
        ↓
cdhit_clustering.sh         # 2. Cluster at 90% identity → osmo_refs_clustered.faa
        ↓
run_makedb.sh               # 3. Build DIAMOND database  → osmodiamond.dmnd
```

## Gene families

| Gene | Function | UniProt query |
|------|----------|---------------|
| `ectA` | L-2,4-diaminobutyric acid acetyltransferase (ectoine synthesis step 1) | `gene:ectA AND reviewed:true AND taxonomy_id:2` |
| `ectB` | Diaminobutyric acid aminotransferase (ectoine synthesis step 2) | `gene:ectB AND reviewed:true AND taxonomy_id:2` |
| `ectC` | Ectoine synthase (ectoine synthesis step 3) | `gene:ectC AND reviewed:true AND taxonomy_id:2` |
| `betL` | Glycine betaine transporter — compatible solute import (Firmicutes) | `gene:betL AND taxonomy_id:2` *(Swiss-Prot + TrEMBL)* |
| `kdpA` | K⁺-translocating ATPase subunit A — high-affinity K⁺ uptake | `gene:kdpA AND reviewed:true AND taxonomy_id:2` |
| `nhaA` | Na⁺/H⁺ antiporter A — Na⁺ extrusion under osmotic stress | `gene:nhaA AND reviewed:true AND taxonomy_id:2` |

All queries are restricted to Bacteria (`taxonomy_id:2`). Swiss-Prot (`reviewed:true`) is used for all families except `betL`, which has only one reviewed entry and therefore includes TrEMBL entries for adequate coverage.

## Files

| File | Description |
|------|-------------|
| `fetch_osmo_refs.py` | Downloads sequences from the UniProt REST API and writes the raw FASTA and manifest |
| `cdhit_clustering.sh` | SLURM batch script — clusters raw sequences at 90% amino acid identity |
| `run_makedb.sh` | SLURM batch script — builds the DIAMOND database from the clustered FASTA |
| `osmo_refs_raw.faa` | Raw (unclustered) reference sequences fetched from UniProt |
| `osmo_refs_clustered.faa` | Clustered representative sequences (CD-HIT output) |
| `osmo_refs_clustered.faa.clstr` | CD-HIT cluster membership file |
| `osmodiamond_manifest.tsv` | Per-family record of sequence counts, UniProt release, fetch date, and query strings |
| `osmodiamond.dmnd` | Final DIAMOND database |

## Usage

### 1. Fetch reference sequences

```bash
python fetch_osmo_refs.py
```

Outputs `osmo_refs_raw.faa` and `osmodiamond_manifest.tsv`.

### 2. Cluster with CD-HIT (SLURM)

```bash
sbatch cdhit_clustering.sh
```

Clusters at **90% amino acid identity** (`-c 0.90`, word size `-n 5`).  
Outputs `osmo_refs_clustered.faa` and `osmo_refs_clustered.faa.clstr`.

### 3. Build the DIAMOND database (SLURM)

```bash
sbatch run_makedb.sh
```

Outputs `osmodiamond.dmnd`.

## Dependencies

All bioinformatics tools are run via Singularity containers (paths set inside each script):

| Tool | Version | Container |
|------|---------|-----------|
| CD-HIT | 4.8.1 | `depot.galaxyproject.org-singularity-cd-hit:4.8.1--h5ca1c30_13` |
| DIAMOND | 2.1.12 | `depot.galaxyproject.org-singularity-diamond-2.1.12--hdb4b4cc_1` |

Python dependencies for `fetch_osmo_refs.py`: `requests` (standard `python3` installation).

## Reproducibility

`osmodiamond_manifest.tsv` records the UniProt release, fetch date, exact query string, and sequence count for each gene family, providing a complete audit trail for methods reporting.
