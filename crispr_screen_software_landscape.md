# Single-Cell CRISPR Screen Analysis: Software Landscape (April 2026)

Comprehensive inventory of tools for analyzing single-cell CRISPR screening data, with emphasis on 10X Genomics Flex v2 compatibility.

---

## 1. Primary Processing

### Cell Ranger multi (10x Genomics)
- **URL**: https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/running-pipelines/cr-flexv2-multi
- **What**: Primary pipeline for Flex v2 data. Processes GEX + CRISPR Guide Capture libraries simultaneously. Flex v2 uses Sample Barcodes (not Probe Barcodes). Outputs gene expression matrices and CRISPR guide assignment per cell.
- **Version required**: Cell Ranger v10.0+ for Flex v2 (v8.0+ for Flex v1)
- **Language**: C++/Python (compiled binary)
- **Actively maintained**: Yes
- **Key details**:
  - Multi config CSV must specify both Sample Barcode and CRISPR Multiplexing Barcode (e.g., BC001+CR001)
  - Barcode auto-pairing is disabled for CRISPR Guide Capture
  - Recommended: set `create-bam=false` for Flex libraries to reduce runtime and disk
  - CRISPR outputs in `crispr_analysis/` directory
  - Guide assignment uses GMM on log-transformed UMI distributions; minimum 3 UMIs per guide required
  - Supports `cellranger aggr` for combining runs (re-runs protospacer calling on combined data)

### STARsolo (alternative)
- **URL**: https://github.com/alexdobin/STAR
- **What**: Open-source alternative to Cell Ranger for alignment/quantification. Faster than Cell Ranger, produces comparable results. Supports feature barcoding for CRISPR guide capture.
- **Language**: C++
- **Actively maintained**: Yes
- **Caveat**: Less turnkey for Flex v2 specifically; requires manual configuration for Flex probe barcode handling

### kallisto|bustools (kb-python)
- **URL**: https://github.com/pachterlab/kb_python
- **What**: Pseudoalignment-based alternative. High concordance with Cell Ranger for feature barcoding (Pearson r=0.99). Much faster than Cell Ranger.
- **Language**: Python/C++
- **Actively maintained**: Yes
- **Caveat**: Like STARsolo, not specifically designed for Flex v2 probe-based chemistry

---

## 2. Guide RNA Assignment

### Cell Ranger built-in
- **What**: Fits a 2-component GMM to log-transformed UMI/cell distribution for each guide. Classifies cells as guide-expressing vs. ambient background. Requires min 3 UMIs.
- **Limitation**: Single method, no flexibility in assignment approach

### crispat (CRISPR guide assignment tool)
- **URL**: https://github.com/velten-group/crispat
- **What**: Implements **11 different guide assignment methods** and facilitates systematic comparison. Methods range from simple UMI thresholds to advanced models accounting for per-cell and per-gRNA variability.
- **Language**: Python (PyPI installable)
- **Stars**: 17 | **Updated**: 2026-02-07
- **Actively maintained**: Yes
- **Paper**: Imkeller et al. (2024) Bioinformatics 40(9):btae535
- **Recommendation**: Best tool for systematically evaluating guide assignment strategies

### SCEPTRE guide assignment
- **What**: SCEPTRE includes 3 principled gRNA assignment methods as part of its pipeline (maximum, mixture, thresholding)
- **See**: SCEPTRE entry below

### Pertpy guide assignment
- **What**: Pertpy wraps Mixscape-based guide assignment (GMM classification of perturbed vs. non-perturbed cells)
- **See**: Pertpy entry below

---

## 3. Perturbation Analysis Tools

### Pertpy (scverse)
- **URL**: https://github.com/scverse/pertpy | Docs: https://pertpy.readthedocs.io/
- **What**: End-to-end Python framework for perturbation analysis in the scverse ecosystem. Implements Mixscape (5-10x faster than Seurat R version), perturbation distances (E-distance, etc.), differential gene expression (multiple methods), enrichment analysis, metadata annotation, and dose-response modeling.
- **Language**: Python
- **Version**: 1.0.6 (March 2026)
- **Stars**: 301 | **Updated**: 2026-04-02
- **Actively maintained**: Yes (scverse core package as of 2025)
- **Paper**: Heumos et al. (2025) Nature Methods, DOI: 10.1038/s41592-025-02909-7
- **Key features**:
  - Mixscape implementation (classify perturbed vs. non-perturbed cells)
  - Multiple DE methods for perturbation screens
  - Perturbation distance metrics
  - Integration with Scanpy/AnnData
  - Optional installs: `pip install 'pertpy[de]'` for DE, `'pertpy[tcoda]'` for compositional analysis

### SCEPTRE
- **URL**: https://github.com/Katsevich-Lab/sceptre | Docs: https://katsevich-lab.github.io/sceptre/
- **What**: Statistically rigorous association testing between perturbations and gene expression. Uses conditional resampling to control for confounders. **10x Genomics recommended tool** (featured in their analysis guide). Best calibration and lowest false positive rate among tested methods.
- **Language**: R
- **Version**: 0.10.3
- **Stars**: 36 | **Updated**: 2026-03-31
- **Actively maintained**: Yes
- **Papers**:
  - Barry et al. (2021) Genome Biology - original SCEPTRE method
  - Barry et al. (2024) Genome Biology - low-MOI extension
  - Barry et al. (2024) Biostatistics - exponential family measurement error models
- **Key features**:
  - Disk-backed analysis (exceeds RAM)
  - Distributed computing via Nextflow
  - 3 gRNA assignment methods
  - Calibration check and power analysis
  - Imports directly from Cell Ranger or Parse CRISPR Detect
  - **Hands-on book**: https://timothy-barry.github.io/sceptre-book/

### Mixscape (Seurat)
- **URL**: https://satijalab.org/seurat/articles/mixscape_vignette
- **What**: Classifies cells as perturbed (KO) or non-perturbed (NP) using GMM on perturbation signatures. Part of Seurat. CalcPerturbSig computes perturbation signature via nearest-neighbor subtraction from non-targeting controls; RunMixscape performs GMM classification.
- **Language**: R
- **Version**: Seurat v5.4.0 (December 2025)
- **Stars**: 2,699 (Seurat total) | **Updated**: 2026-04-03
- **Actively maintained**: Yes
- **Paper**: Papalexi et al. (2021) Nature Genetics
- **Note**: Also reimplemented in pertpy (Python) with significant speedup

### MUSIC (Model-based Understanding of Single-cell CRISPR screening)
- **URL**: https://github.com/bm2-lab/MUSIC
- **What**: Uses topic model framework to capture functional topics of perturbed cells. Assesses data quality, knockout efficiency, and estimates perturbation effects on whole gene expression profiles. Detects subtle expression changes.
- **Language**: Python
- **Limitation**: Cannot model cells with multiple perturbations; relies on DE genes between perturbed and control cells
- **Paper**: Duan et al. (2019) Nature Communications

### scMAGeCK
- **URL**: https://bitbucket.org/weililab/scmageck
- **What**: Single-cell adaptation of MAGeCK framework. Two modules: RRA (infers gene regulatory relationships using cell rankings, accounts for dropout) and LR (infers gene regulatory networks on all gene expressions).
- **Language**: R/Python
- **Paper**: Yang et al. (2020) Genome Biology
- **Strengths**: RRA achieves lowest false positive rate; detects subtle non-linear expression changes
- **Limitation**: Only supports CROP-seq data; cannot determine sgRNA-barcode associations from other platforms

### MIMOSCA
- **URL**: https://github.com/asncd/MIMOSCA
- **What**: Regularized linear model (elastic net) predicting gene expression as linear combination of guide effects. Designed for Perturb-seq data. Fast, scalable, parallelizable.
- **Language**: Python (Jupyter)
- **Stars**: 97 | **Updated**: 2026-03-05
- **Paper**: Dixit et al. (2016) Cell
- **Note**: Original Perturb-seq analysis method; still referenced but somewhat dated

### SCREE
- **URL**: https://github.com/wanglabtongji/SCREE
- **What**: Comprehensive pipeline for single-cell multi-modal CRISPR screen data. Handles RNA, ATAC, and multimodal readouts. Performs alignment, sgRNA assignment, QC, clustering, perturbation enrichment, efficiency modeling, gene regulatory score calculation, and functional analysis. Generates HTML summary reports.
- **Language**: R
- **Stars**: 10 | **Updated**: 2024-09-28
- **Paper**: Song et al. (2023) Briefings in Bioinformatics
- **Actively maintained**: Appears less active recently

### Perturbio
- **URL**: https://github.com/Siavashghaffari/Perturbio
- **What**: Comprehensive Crop-Seq analysis pipeline for CRISPR perturbation screens at single-cell resolution
- **Language**: Python
- **Updated**: 2026-04-01
- **Status**: Newer tool, less established

---

## 4. Standard scRNA-seq Frameworks (Integration with CRISPR Workflows)

### Scanpy
- **URL**: https://github.com/scverse/scanpy | Docs: https://scanpy.readthedocs.io/
- **What**: Core Python framework for scRNA-seq. All Python CRISPR analysis tools (pertpy, crispat) use AnnData/Scanpy as foundation. Standard preprocessing, clustering, DE, visualization.
- **Language**: Python
- **Stars**: 2,401 | **Version**: 1.11+ | **Updated**: 2026-04-03
- **CRISPR integration**: Pertpy is the bridge between Scanpy and CRISPR-specific analysis

### Seurat
- **URL**: https://github.com/satijalab/seurat | Docs: https://satijalab.org/seurat/
- **What**: Core R framework for scRNA-seq. Has built-in Mixscape for CRISPR analysis. CalcPerturbSig + RunMixscape provide direct CRISPR support.
- **Language**: R
- **Stars**: 2,699 | **Version**: 5.4.0 | **Updated**: 2026-04-03
- **CRISPR integration**: Native Mixscape vignette; mixscape_seurat Snakemake workflow available

### scvi-tools
- **URL**: https://github.com/scverse/scvi-tools | Docs: https://docs.scvi-tools.org/
- **What**: Deep probabilistic models for scRNA-seq. scVI for integration, scANVI for label transfer, differential expression via probabilistic framework. GPU accelerated.
- **Language**: Python
- **Stars**: 1,592 | **Updated**: 2026-04-03
- **CRISPR integration**: No CRISPR-specific modules, but scVI latent space useful for batch correction across perturbation experiments; probabilistic DE useful for perturbation testing

---

## 5. Differential Expression for Perturbations

### SCEPTRE (conditional resampling)
- Best calibrated method for perturbation-gene association testing
- Specifically designed for single-cell CRISPR screens
- Addresses sparsity, confounding, and model misspecification
- See full entry above

### Pertpy DE module
- Multiple DE methods accessible via `pip install 'pertpy[de]'`
- Wraps various statistical tests optimized for perturbation comparisons

### Pseudo-bulk approaches
- Recommended by many best-practices guides for perturbation DE
- DESeq2 / edgeR on pseudo-bulk aggregated by perturbation + replicate
- Available via Scanpy (`rank_genes_groups`) or dedicated packages

### Perturbation Score (PS) method
- Published in Nature Cell Biology (2025)
- Models perturbation responses as a continuous variable (0 to 1)
- More flexible than binary Mixscape classification
- Cell-type-specific analysis supported
- Paper: "Decoding heterogeneous single-cell perturbation responses"

### E-distance (scPerturb)
- **URL**: https://scperturb.org
- General distance measure between sets of single-cell profiles
- Non-parametric; works well for quantifying perturbation effects
- Paper: Peidli et al. (2024) Nature Methods

---

## 6. Gene Program / Pathway Analysis

### decoupler
- **URL**: https://github.com/scverse/decoupler | Docs: https://decoupler.readthedocs.io/
- **What**: Infers enrichment scores from omics data using prior knowledge. Maps profiles to TFs, pathways, kinases using GSEA, GSVA, linear models. Works with bulk, single-cell, and spatial data. **Now a scverse core package (2025)**.
- **Language**: Python (also R version: decoupleR)
- **Stars**: 265 | **Updated**: 2026-04-03
- **Key finding**: Univariate linear model (ULM) outperforms other methods in benchmarks
- **Paper**: Badia-i-Mompel et al. (2022) Bioinformatics

### GSEApy
- **URL**: https://github.com/zqfang/GSEApy | Docs: https://gseapy.readthedocs.io/
- **What**: Python GSEA implementation with Rust backend. 7 sub-commands: gsea, prerank, ssgsea, gsva, replot, enrichr, biomart. Interface to Enrichr web services.
- **Language**: Python (Rust backend)
- **Stars**: 697 | **Updated**: 2026-04-01
- **Paper**: Fang et al. (2023) Bioinformatics

### MAGeCKFlute
- **URL**: https://bioconductor.org/packages/MAGeCKFlute/
- **What**: Downstream analysis of MAGeCK/MAGeCK-VISPR results. QC, normalization, batch effect removal, copy-number bias correction, pathway enrichment (GO, KEGG, Reactome), protein complex enrichment.
- **Language**: R (Bioconductor)
- **Paper**: Wang et al. (2019) Nature Protocols

### Enrichr / enrichment databases
- **KEGG**: pathway enrichment
- **Reactome**: pathway enrichment
- **GO**: gene ontology
- **MSigDB**: gene set collections
- All accessible via GSEApy or decoupler

---

## 7. Visualization

### Standard frameworks
- **Scanpy**: UMAP, heatmaps, dotplots, volcano plots, stacked violin plots for perturbation groups
- **Seurat**: Same plus Mixscape-specific visualizations (perturbation score ridge plots, guide classification plots)
- **Pertpy**: Built-in perturbation-specific plotting (perturbation distance heatmaps, correlation matrices)

### SCEPTRE visualization
- Built-in `plot()` function at each pipeline stage
- Calibration plots, power analysis curves, volcano plots for discovery

### MAGeCK-VISPR
- **URL**: https://bitbucket.org/liulab/mageck-vispr
- **What**: Web-based interactive visualization frontend for CRISPR screen results. Publication-ready SVG output. Programmatic Vega specification export.
- **Language**: Python/JavaScript

### ComplexHeatmap (R)
- Commonly used for clustered perturbation correlation matrices and guide-level heatmaps

### PerturBase (web database)
- **URL**: http://www.perturbase.cn/
- **What**: Interactive visualization and exploration of 122 single-cell perturbation datasets. QC, DE, functional analysis, and perturbation relationship visualization. Free, no registration.
- **Paper**: Wang et al. (2025) Nucleic Acids Research

---

## 8. Emerging / New Tools (2024-2026)

### VIPerturb-seq
- **URL**: https://www.biorxiv.org/content/10.64898/2026.02.12.705613v1
- **What**: Platform for genome-wide Perturb-seq using probe-based detection with split probe strategy. Enables phenotypic enrichment and improved throughput for routine genome-scale screens.
- **Year**: 2026 (bioRxiv)
- **Relevance**: Directly relevant to Flex v2 probe-based approach

### Perturb-FISH / Perturb-Multi / Perturb-DBiT
- Spatial transcriptomics + CRISPR screening
- Perturb-FISH: imaging spatial transcriptomics + optical guide detection (Cell, 2025)
- Perturb-Multi: paired imaging and sequencing in intact tissue (Cell, 2025)
- **Relevance**: Next-generation extensions; not directly relevant to Flex v2 but represent field direction

### PerturbSeq.db
- **What**: Comprehensive database of 189 datasets from 77 studies (~165 scRNA-seq + 24 scATAC-seq). Uniform processing pipeline for consistency.
- **Year**: 2025

### scPerturBench
- **URL**: https://github.com/bm2-lab/scPerturBench
- **What**: Benchmarking framework for perturbation prediction methods. 27 methods, 29 datasets, 6 metrics.
- **Paper**: Nature Methods (2025)

### Systema
- **URL**: https://github.com/mlbio-epfl/systema
- **What**: Evaluation framework that reveals current perturbation prediction methods barely outperform simple baselines. Quantifies systematic variation bias across 10 datasets.
- **Language**: Python
- **Stars**: 58 | **Updated**: 2026-03-24
- **Paper**: Brbic et al. (2025) Nature Biotechnology
- **Key finding**: Simple baselines perform comparably to complex deep learning methods

### Cell Painting CRISPR screening
- Optical pooled screening with morphological profiling
- Self-supervised deep learning for de novo gene function inference
- Paper: Nature Communications (2025)

---

## 9. Perturbation Response Modeling / Prediction

**IMPORTANT CAVEAT**: Multiple 2025 benchmarks (Nature Methods, Nature Biotechnology) show that deep learning methods do NOT consistently outperform simple linear baselines for perturbation prediction. Use these tools with appropriate skepticism.

### GEARS
- **URL**: https://github.com/snap-stanford/GEARS
- **What**: Graph-enhanced gene activation/repression simulator. Uses deep learning + gene-gene knowledge graph to predict transcriptional responses to single and multi-gene perturbations.
- **Language**: Python
- **Stars**: 352 | **Updated**: 2026-04-03
- **Paper**: Roohani et al. (2023) Nature Biotechnology

### CPA (Compositional Perturbation Autoencoder)
- **URL**: https://github.com/facebookresearch/CPA
- **What**: Deep generative model combining interpretability of linear models with deep learning flexibility. Predicts responses for unseen dosages, cell types, time points, and species.
- **Language**: Python
- **Stars**: 185 | **Updated**: 2026-03-30
- **Paper**: Lotfollahi et al. (2023) Molecular Systems Biology

### scGen
- **URL**: https://github.com/theislab/scgen
- **What**: Deep generative model (VAE-based) to predict perturbation effects on new cell populations. Transfer learning approach.
- **Language**: Python
- **Stars**: 340 | **Updated**: 2026-03-27
- **Paper**: Lotfollahi et al. (2019) Nature Methods

### scLAMBDA
- **URL**: https://github.com/gefeiwang/scLAMBDA
- **What**: Deep generative framework using gene embeddings from LLMs. Disentangles basal cell states from perturbation-specific representations. Handles single and combinatorial perturbations.
- **Language**: Python
- **Stars**: 25 | **Updated**: 2026-03-31
- **Paper**: Wang et al. (2024) bioRxiv

### scREPA
- **What**: Cycle-consistent representation alignment for perturbation response prediction
- **Year**: 2025

---

## 10. Quality Control

### Cell Ranger QC outputs
- Web summary HTML with guide capture metrics
- Barcode rank plots
- Guide assignment statistics
- Per-guide UMI distribution

### SCEPTRE QC module
- Dedicated QC step in pipeline
- Assesses guide capture efficiency per cell
- Calibration check to verify false positive control
- Power analysis for discovery

### crispat
- Systematic comparison of 11 guide assignment methods reveals assignment quality
- Useful for QC of guide capture

### SCREE QC
- Cell quality assessment
- sgRNA knockout efficiency evaluation
- Cell number per perturbation tracking
- Perturbation enrichment evaluation

### General best practices for QC
- Target 100-200 cells per targeting sgRNA
- 500-1000 cells for non-targeting controls
- 10% of guide pool as non-targeting controls
- Each targeting guide >= 2% of overall pool
- Min 3 UMIs per guide for positive assignment
- Min 2,000 reads/cell for CRISPR Guide Capture library (10x recommendation)
- Verify guide capture efficiency in pilot before full experiment
- 3-5 gRNAs per targeted gene recommended

### FBA (Feature Barcoding Analysis)
- **URL**: https://github.com/jkhe/fba
- **What**: Flexible preprocessing for quality control, quantification, demultiplexing, and visualization of feature barcoding assays including CRISPR.
- **Paper**: He et al. (2022) Bioinformatics

---

## 10x Genomics Recommended Workflows

1. **Primary processing**: Cell Ranger multi v10.0+ with Flex v2 multi config
2. **CRISPR analysis**: 10x officially recommends SCEPTRE (featured analysis guide)
3. **Technical note**: CG000814 "CRISPR Screening with GEM-X Flex Gene Expression" (https://cdn.10xgenomics.com/image/upload/v1744998417/support-documents/CG000814_TechnicalNote_CRISPR_Screening_with_GEM-X_Flex_Gene_Expression_RevA.pdf)
4. **SCEPTRE tutorial on 10x**: https://www.10xgenomics.com/analysis-guides/single-cell-crispr-screen-analysis-with-sceptre

---

## Tutorials and Best Practices

| Resource | URL | Focus |
|----------|-----|-------|
| Single-Cell Best Practices (perturbation chapter) | https://www.sc-best-practices.org/conditions/perturbation_modeling.html | Comprehensive theory + practice |
| SCEPTRE Hands-On Book | https://timothy-barry.github.io/sceptre-book/ | Step-by-step SCEPTRE analysis |
| 10x SCEPTRE Analysis Guide | https://www.10xgenomics.com/analysis-guides/single-cell-crispr-screen-analysis-with-sceptre | 10x data + SCEPTRE |
| Seurat Mixscape Vignette | https://satijalab.org/seurat/articles/mixscape_vignette | R/Seurat CRISPR workflow |
| Pertpy Documentation | https://pertpy.readthedocs.io/ | Python end-to-end perturbation |
| mixscape_seurat Snakemake | https://github.com/epigen/mixscape_seurat | Automated Mixscape pipeline |
| 10x Flex v2 CRISPR Tech Note | CG000814 (PDF link above) | Experimental + computational |

---

## Neurodegenerative Disease / Neuronal Relevance

### CRISPRbrain
- **URL**: https://crisprbrain.org
- **What**: Data commons for functional genomics of neurodegenerative diseases. Free, open access. Enables systematic comparison of gene function across cell types. Includes CRISPRi/CRISPRa screen data from iPSC-derived neurons.
- **Lab**: Kampmann Lab (UCSF)
- **Funded by**: NIH + Chan Zuckerberg Initiative
- **Paper**: Tian, Kampmann et al. (2021) Nature Neuroscience

### Key neurodegenerative CRISPR screen studies
- **Neddylation/AD screen** (2024): Genome-wide CRISPR screen identified neddylation pathway as regulator of neuronal aging and AD neurodegeneration in human stem cell model (Cell Stem Cell)
- **Tau proteostasis screen** (2025): CRISPR screens in iPSC-derived neurons uncovered UFMylation and GPI anchor biosynthesis controlling tau oligomer levels (Cell)
- **Lysosomal failure/ferroptosis** (2021): CRISPRi/a screens in human neurons linked lysosomal failure to ferroptosis (Nature Neuroscience)
- **Synaptic excitability** (2024): CRISPRi screen with CaMPARI2 identified 153 genes affecting synaptic excitability in iPSC-derived neurons (bioRxiv)
- **Microglia QTL + CRISPR** (2025): Integrated QTL mapping and CRISPR screening in pooled iPSC-derived microglia (bioRxiv)

### Analysis considerations for neuronal cells
- iPSC-derived neurons have unique transcriptomic signatures; batch effects between differentiations are significant
- CRISPRi (interference) often preferred over Cas9 knockout for post-mitotic neurons
- Lower guide capture efficiency in neurons compared to cell lines; plan for higher cell numbers
- scvi-tools/scVI useful for integration across differentiation batches

---

## Recommended Pipeline for Flex v2 CRISPR Screens

Based on current tool maturity and 10x compatibility:

```
1. Primary processing:     Cell Ranger multi v10.0+ (required for Flex v2)
2. Guide assignment:       crispat (systematic comparison) or SCEPTRE built-in
3. QC:                     SCEPTRE QC module + Cell Ranger web summary
4. Perturbation analysis:
   - R pathway:            SCEPTRE (DE testing) + Seurat/Mixscape (classification)
   - Python pathway:       pertpy (Mixscape + DE) within Scanpy ecosystem
5. DE for perturbations:   SCEPTRE (most rigorous) or pseudo-bulk DESeq2
6. Pathway/enrichment:     decoupler (Python) or MAGeCKFlute (R)
7. Prediction (optional):  GEARS or CPA (with skepticism per 2025 benchmarks)
8. Visualization:          Scanpy/Seurat standard + SCEPTRE built-in plots
```

---

## Key Reference Datasets

| Resource | URL | Content |
|----------|-----|---------|
| scPerturb | https://scperturb.org | 44 harmonized perturbation datasets |
| PerturBase | http://www.perturbase.cn/ | 122 datasets, 5M cells |
| PerturbSeq.db | (published 2025) | 189 datasets from 77 studies |
| Genome-Wide Perturb-Seq | https://gwps.wi.mit.edu/ | Replogle et al. genome-scale data |
| CRISPRbrain | https://crisprbrain.org | Neurodegeneration-focused screens |

---

*Generated April 2026. Tools and versions should be verified before pipeline implementation.*
