# 10X Flex v2 CRISPR Screening Tools

Tools for designing and analyzing CRISPR screens on the 10X Genomics Chromium Flex v2 platform.

This repository contains two independent Python packages:

1. **flex-crispr-probe-designer** -- Probe design, oligo ordering, and experiment planning
2. **flex-v2-analysis** -- Downstream analysis pipeline from Cell Ranger output through differential expression

Both tools target Python 3.12+ and use [uv](https://docs.astral.sh/uv/) for environment management.

### Validation status

These tools are under active development. The probe designer generates sequences and configurations following the 10X SAM001062 technical note but has not been used in a wet-lab experiment. The analysis pipeline has been tested on a 100k-cell subsample of the 10X public K562 Flex CRISPRi dataset. See the Validation section in each tool's README for specifics.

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

### Validation

- Probe sequences and protocol constants follow 10X Genomics SAM001062 Rev A. They have not been independently verified in a wet-lab experiment.
- The Cell Ranger feature reference pattern for the **preferred scaffold** has been verified against 10X's public K562 Flex CRISPR dataset. The A>T substitution and custom scaffold patterns follow the same construction but have not been checked against real data.
- Spike-in pool volumes are taken directly from the SAM001062 planning table. Verify your IDT stock concentrations match before ordering.
- Cryptic exon probes: pre-fetched hg38 sequences are available for STMN2 and UNC13A only. HDGFL2, KALRN, and SYT7 have coordinates and references but no sequences -- fetch from UCSC Genome Browser before designing probes for those genes.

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

| Notebook | Purpose | Status |
|----------|---------|--------|
| `00_flex_qc_dashboard.py` | Flex-specific QC: probe detection, guide capture rates, multiplet assessment | Tested on K562 |
| `01_qc_and_preprocessing.py` | Load Cell Ranger output, filter cells, normalize, compute UMAP | Tested on K562 |
| `02_guide_assignment.py` | Assign guides to cells using UMI thresholds | Tested on K562 |
| `03_differential_expression.py` | Differential expression per perturbation with GO enrichment | DE tested; enrichment untested |
| `04_sceptre_analysis.py` | Export sparse matrices and metadata for SCEPTRE (R) | Data export only; R code is a template |

Standalone scripts in `scripts/` provide automated versions of the same workflow.

### Modules

Reusable Python modules in `src/flex_v2_analysis/`:

| Module | Purpose |
|--------|---------|
| `io.py` | Load Cell Ranger multi output, split GEX and CRISPR layers |
| `qc.py` | GEX quality control with Flex-aware defaults |
| `flex_qc.py` | Flex v2-specific QC dashboard and metrics |
| `perturbation.py` | Guide assignment (threshold-based; pertpy Mixscape is experimental) |
| `differential.py` | Per-perturbation DE and pathway enrichment |

### Validation

- The pipeline has been tested on a 100k-cell subsample of the 10X public K562 GEM-X Flex CRISPRi dataset (1.2M cells total, 6,903 guides, 848 target genes). QC, threshold-based guide assignment, and Wilcoxon DE have been run end-to-end.
- pertpy Mixscape guide assignment is included but has not been validated on Flex data. It is currently commented out in the notebooks. Use threshold assignment for initial work and test Mixscape on your data before relying on it.
- The SCEPTRE notebook (04) exports data in the expected format but the R analysis code is a starting template. It has not been run end-to-end.
- GSEApy enrichment code exists but has not been tested on real data.
- QC default thresholds (min 200 genes, max 8000 genes, max 5% mito) are conservative starting points. Flex data typically shows very low mitochondrial content (<1%). Review the QC distributions for your data before filtering.
- Guide assignment with `max_guides=1` labels cells with 2+ detected guides as multiplets. For the K562 dataset this excludes ~38% of cells. Adjust `max_guides` if your library design expects multiple guides per cell.

### Practice dataset

The pipeline includes support for the 10X public K562 GEM-X Flex CRISPRi dataset:

```bash
mkdir -p data/10x_flex_crispr_k562
cd data/10x_flex_crispr_k562
curl -LO https://cf.10xgenomics.com/samples/cell-exp/9.0.0/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate_count_filtered_feature_bc_matrix.h5
curl -LO https://cf.10xgenomics.com/samples/cell-exp/9.0.0/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate_count_feature_reference.csv
```

---

## References

- Probe design constants derived from 10X Genomics SAM001062 Rev A ("CRISPR with Flex v2: Custom Probe Design and Workflow Overview")
- Cell Ranger feature reference pattern (preferred scaffold) validated against 10X K562 dataset
- SCEPTRE: Barry et al. (2024) Genome Biology. [sceptre-book](https://timothy-barry.github.io/sceptre-book/)
- pertpy: Heumos et al. (2025) Nature Methods. [pertpy docs](https://pertpy.readthedocs.io/)

## License

MIT
