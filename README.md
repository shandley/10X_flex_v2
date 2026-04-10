# 10X Flex v2 CRISPR Screening Tools

Tools for designing and analyzing CRISPR screens on the 10X Genomics Chromium Flex v2 platform.

This repository contains two independent Python packages:

1. **flex-crispr-probe-designer** -- Probe design, oligo ordering, and experiment planning
2. **flex-v2-analysis** -- Downstream analysis pipeline from Cell Ranger output through differential expression

Both tools target Python 3.12+ and use [uv](https://docs.astral.sh/uv/) for environment management.

---

## flex-crispr-probe-designer

Generates everything needed to go from a guide RNA library to a Flex v2 CRISPR screen: IDT probe ordering sheets, Cell Ranger feature references, spike-in pool tables, and experiment plans.

### Installation

```bash
cd flex_crispr_probe_designer
uv sync
```

### Usage

```bash
# Design probes from a guide library CSV
flex-crispr design guides.csv -o output/

# Plan an experiment (cells, reagents, sequencing) for N guides
flex-crispr plan 5000

# Validate a guide library for errors
flex-crispr validate guides.csv

# Generate Cell Ranger multi config CSVs from a sample sheet
flex-crispr config sample_sheet.csv \
  --probe-set output/rhs_opool.csv \
  --gex-fastqs /data/gex \
  --crispr-fastqs /data/crispr \
  --feature-ref output/feature_reference.csv \
  -o output/

# Look up TDP-43 cryptic exons with hg38 coordinates
flex-crispr cryptic-exons
flex-crispr cryptic-exons STMN2
```

### Input

Guide library CSV with columns for guide ID, spacer sequence, and target gene. Column names are flexible (e.g. `guide_id`/`id`/`name`, `spacer_sequence`/`spacer`/`protospacer`, `target_gene`/`gene`/`target`).

```csv
guide_id,spacer_sequence,target_gene
sg_BRCA1_1,GAATGGGAACGTACGGGAAA,BRCA1
sg_NT_1,ACGGAGGCTAAGCGTCGCAA,Non-Targeting
```

### Output

| File | Description |
|------|-------------|
| `probe_ordering.csv` | IDT ordering sheet with LHS and all RHS probes |
| `rhs_opool.csv` | IDT oPool format for bulk RHS synthesis |
| `feature_reference.csv` | Cell Ranger multi-compatible feature reference |
| `spikein_pool.csv` | Volumes for spike-in pool preparation |
| `experiment_plan.txt` | Cells, hybridizations, GEM wells, sequencing depth |

### Scaffold options

The tool supports the preferred scaffold (default), the A>T substitution scaffold (with LNA modifications), and user-provided custom scaffolds:

```bash
flex-crispr design guides.csv --scaffold at-substitution
flex-crispr design guides.csv --custom-scaffold "AGAGCTATGCTGGAAACAGCATAGC"
```

---

## flex-v2-analysis

Analysis pipeline for Flex v2 CRISPR screen data. Processes Cell Ranger multi output through QC, guide assignment, differential expression, and export for SCEPTRE.

### Installation

```bash
cd flex_v2_analysis
uv sync
```

### Pipeline

The pipeline is organized as percent-format Python notebooks (runnable as notebooks in VS Code or JupyterLab). Run them in order:

| Notebook | Purpose |
|----------|---------|
| `00_flex_qc_dashboard.py` | Flex-specific QC: probe detection, guide capture rates, multiplet assessment |
| `01_qc_and_preprocessing.py` | Load Cell Ranger output, filter cells, normalize, compute UMAP |
| `02_guide_assignment.py` | Assign guides to cells using UMI thresholds or pertpy Mixscape |
| `03_differential_expression.py` | Differential expression per perturbation with GO enrichment |
| `04_sceptre_analysis.py` | Export sparse matrices and metadata for SCEPTRE (R) |

Standalone scripts in `scripts/` provide automated versions of the same workflow.

### Modules

Reusable Python modules in `src/flex_v2_analysis/`:

| Module | Purpose |
|--------|---------|
| `io.py` | Load Cell Ranger multi output, split GEX and CRISPR layers |
| `qc.py` | GEX quality control with Flex-aware defaults |
| `flex_qc.py` | Flex v2-specific QC dashboard and metrics |
| `perturbation.py` | Guide assignment (threshold and pertpy Mixscape) |
| `differential.py` | Per-perturbation DE and pathway enrichment |

### Practice dataset

The pipeline includes support for the 10X public K562 GEM-X Flex CRISPRi dataset (1.2M cells, 6,903 guides, 848 target genes):

```bash
mkdir -p data/10x_flex_crispr_k562
cd data/10x_flex_crispr_k562
curl -LO https://cf.10xgenomics.com/samples/cell-exp/9.0.0/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate_count_filtered_feature_bc_matrix.h5
curl -LO https://cf.10xgenomics.com/samples/cell-exp/9.0.0/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate_count_feature_reference.csv
```

---

## References

- Probe design constants derived from 10X Genomics SAM001062 Rev A ("CRISPR with Flex v2: Custom Probe Design and Workflow Overview")
- Cell Ranger feature reference patterns validated against 10X technical note CG000814
- SCEPTRE: Barry et al. (2024) Genome Biology. [sceptre-book](https://timothy-barry.github.io/sceptre-book/)
- pertpy: Heumos et al. (2025) Nature Methods. [pertpy docs](https://pertpy.readthedocs.io/)

## License

MIT
