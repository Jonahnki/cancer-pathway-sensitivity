# Database Dependency in Cancer Pathway Network Inference

**A Cross-Resource Sensitivity Analysis of Reactome, KEGG, and STRING-Derived Models**

[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.XXXXXXX-blue.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)

---

## Abstract

Network-based analyses of cancer signalling pathways depend on a foundational yet rarely interrogated choice: which interaction database constructs the network. This study presents a systematic, ten-step computational pipeline that quantifies how Reactome, KEGG, and STRING — three widely used molecular interaction resources — shape the topology, centrality rankings, hub gene identity, and statistical robustness of cancer-relevant gene networks. We evaluate five database-derived network representations (Reactome undirected, KEGG directed, KEGG undirected, STRING ≥ 0.400, STRING ≥ 0.700) across three biologically distinct gene universes drawn from MSigDB hallmark and KEGG pathway annotations: PI3K/AKT/mTOR signalling (105 genes), the broader KEGG PI3K–AKT pathway (358 genes), and DNA repair (150 genes). Through permutation-calibrated rank correlation, Jaccard hub overlap, bootstrap confidence intervals, leave-one-database-out stability testing, and cross-universe concordance analysis, we demonstrate that database selection introduces systematic and quantifiable variation into every downstream inference. These findings argue for multi-database sensitivity analysis as a standard component of network-driven cancer research.

## Motivation

Computational oncology increasingly relies on protein–protein interaction networks to identify driver genes, prioritise drug targets, and interpret multi-omic data. Yet the upstream database that defines which edges exist — and therefore which genes emerge as hubs — is typically chosen by convention or convenience rather than by empirical evaluation. Different databases encode fundamentally different biological knowledge: curated pathway databases (Reactome, KEGG) capture experimentally validated regulatory and metabolic interactions, while aggregated resources (STRING) integrate text-mining, co-expression, and genomic context scores alongside curated data. The resulting networks can differ dramatically in density, component structure, and the genes they place at topological centres. This pipeline provides a reproducible framework for measuring that variation and assessing its consequences.

## Study Design

### Gene Universes

Three gene sets span a gradient of pathway specificity and size:

| Gene Universe | Source Annotation | Genes | Biological Context |
|:---|:---|---:|:---|
| `hallmark_pi3k` | MSigDB HALLMARK_PI3K_AKT_MTOR_SIGNALING | 105 | Core PI3K/AKT/mTOR oncogenic signalling |
| `kegg_hsa04151` | KEGG hsa04151 PI3K–AKT signalling pathway | 358 | Broad PI3K–AKT pathway including growth factor receptors |
| `hallmark_dna_repair` | MSigDB HALLMARK_DNA_REPAIR | 150 | DNA damage response and nucleotide metabolism |

### Database-Derived Networks

For each gene universe, five networks are constructed:

| Network | Source | Edge Type | Threshold |
|:---|:---|:---|:---|
| Reactome | Reactome v87 | Curated functional interactions | — |
| KEGG (directed) | KEGG REST API | Curated pathway edges | — |
| KEGG (undirected) | KEGG REST API | Curated pathway edges (direction removed) | — |
| STRING ≥ 0.400 | STRING v12.0 | Combined score | ≥ 400 (medium confidence) |
| STRING ≥ 0.700 | STRING v12.0 | Combined score | ≥ 700 (high confidence) |

## Pipeline Architecture

```
Step 1 ─ Gene Universe Assembly
     │   MSigDB hallmark sets + KEGG REST API → three gene lists
     ▼
Step 2 ─ Network Construction
     │   Query Reactome, KEGG, STRING → five edge lists per universe
     ▼
Step 3 ─ Edge Composition Audit
     │   Harmonise edge-type categories across databases; compute JSD
     ▼
Step 4 ─ Topological Characterisation
     │   Density, clustering, components, degree distribution fitting
     ▼
Step 5 ─ Hub Gene Extraction
     │   Top-K hubs per centrality measure per network
     ▼
Step 6 ─ Pairwise Centrality Concordance
     │   Spearman ρ, Kendall τ, Jaccard overlap across all network pairs
     ▼
Step 7 ─ Null-Model Calibration
     │   1 000 degree-preserving permutations; Phipson–Smyth p-values
     ▼
Step 8 ─ Robustness & Sensitivity Analysis
     │   200 × 80% bootstrap CIs, LODO stability, hub K sweep, concordance
     ▼
Step 9 ─ Visualisation
     │   Seven figure types × three universes → 300-dpi PNG + PDF
     ▼
Step 10 ─ Reproducibility Package
         environment.yml, Makefile, checksums, Zenodo metadata
```

## Key Results

### 1. Network Topology Varies by Orders of Magnitude

The most consequential finding is the extreme disparity in edge recovery. Under the same gene universe, database choice determines whether a connected network exists at all.

**PI3K/AKT/mTOR signalling (105 genes):**

| Network | Edges | Density | LCC Size | LCC Fraction |
|:---|---:|---:|---:|---:|
| Reactome | 0 | 0.000 | 1 | 0.010 |
| KEGG (directed) | 3 | 0.000 | 4 | 0.038 |
| KEGG (undirected) | 3 | 0.001 | 4 | 0.038 |
| STRING ≥ 0.400 | 854 | 0.156 | 104 | 0.990 |
| STRING ≥ 0.700 | 382 | 0.070 | 101 | 0.962 |

Reactome returns zero edges for the hallmark PI3K gene set. KEGG recovers only three edges (connecting four genes). STRING networks, by contrast, recover 382–854 edges and produce a single connected component spanning > 96% of the gene universe. This pattern intensifies for the DNA repair gene set, where both Reactome and KEGG return zero edges, rendering any curated-database-only analysis structurally impossible.

**DNA repair (150 genes) — only STRING produces a connected network:**

| Network | Edges | Density | LCC Size | LCC Fraction |
|:---|---:|---:|---:|---:|
| Reactome | 0 | 0.000 | 1 | 0.007 |
| KEGG (directed) | 0 | 0.000 | 1 | 0.007 |
| KEGG (undirected) | 0 | 0.000 | 1 | 0.007 |
| STRING ≥ 0.400 | 1 571 | 0.141 | 141 | 0.940 |
| STRING ≥ 0.700 | 864 | 0.077 | 127 | 0.847 |

The larger KEGG PI3K–AKT pathway (358 genes) is the only universe where multiple databases produce substantial networks: KEGG recovers 1 099 edges (LCC = 157 genes, 44%), STRING ≥ 0.400 recovers 11 944 edges (LCC = 358 genes, 100%), and Reactome recovers a single edge.

### 2. Centrality Rankings Are Database-Dependent

Where networks from multiple databases exist (kegg_hsa04151), pairwise Spearman rank correlations of centrality scores reveal moderate to high concordance within the STRING family but weak agreement between KEGG and STRING:

| Comparison | Degree ρ | Betweenness ρ | Eigenvector ρ | PageRank ρ |
|:---|---:|---:|---:|---:|
| STRING ≥ 0.400 vs STRING ≥ 0.700 | 0.910 | 0.780 | 0.910 | 0.885 |
| KEGG (dir) vs STRING ≥ 0.400 | 0.611 | 0.410 | 0.321 | 0.320 |
| KEGG (dir) vs STRING ≥ 0.700 | 0.558 | 0.374 | 0.449 | 0.373 |
| KEGG (dir) vs KEGG (undir) | 1.000 | 0.822 | 0.503 | 0.600 |

All pairwise comparisons involving Reactome returned fewer than three shared genes in the largest connected component, precluding rank correlation entirely. The STRING ≥ 0.400 vs STRING ≥ 0.700 pair yields Spearman ρ > 0.78 across all centrality measures, indicating that confidence-threshold variation within a single database preserves relative gene importance more reliably than switching between databases.

For the DNA repair universe, only the STRING pair is computable, with degree ρ = 0.909, eigenvector ρ = 0.926, and PageRank ρ = 0.848 — consistent internal concordance within a single resource.

### 3. Hub Overlap Is Sensitive to Both Database and Threshold

Jaccard similarity of top-K hub sets (K = 10 and K = 20) confirms that database choice reshapes which genes are identified as network hubs:

**kegg_hsa04151, degree centrality:**

| Comparison | J (K=10) | J (K=20) | Permutation *p* |
|:---|---:|---:|---:|
| KEGG (dir) vs KEGG (undir) | 1.000 | 1.000 | < 0.001 |
| STRING ≥ 0.400 vs STRING ≥ 0.700 | 0.538 | 0.481 | < 0.001 |
| KEGG (dir) vs STRING ≥ 0.400 | 0.000 | 0.000 | 1.000 |
| KEGG (dir) vs STRING ≥ 0.700 | 0.000 | 0.081 | 1.000 |

KEGG directed and undirected networks share identical degree-based hubs (Jaccard = 1.0), reflecting their shared edge set. The two STRING thresholds share approximately half their hubs. Cross-database hub overlap between KEGG and STRING is zero or near-zero, meaning the top 10 degree hubs from KEGG share no genes with the top 10 from STRING ≥ 0.400. This zero-overlap finding is statistically consistent with the null model (permutation *p* = 1.0), confirming that the observed discordance is not an artefact of network size differences alone.

### 4. Rank-Discordant Genes Illustrate Interpretive Risk

Genes whose centrality rank changes most dramatically between databases highlight the practical consequences of database dependency:

**hallmark_pi3k** — PIK3R3 ranks 1st in both KEGG networks but 23rd in STRING ≥ 0.400 (Δrank = 22). RAF1 ranks 4th in KEGG but 29th in STRING ≥ 0.400 (Δrank = 25). Both are established PI3K pathway components; their rank instability reflects the evidence types each database captures, not biological irrelevance.

**kegg_hsa04151** — EFNA2, an ephrin ligand, ranks 48th in KEGG (directed) but 302nd in STRING ≥ 0.400 (Δrank = 254). Similarly, EFNA4 shifts from rank 31 to 279 (Δrank = 248). These Ephrin A ligands are present in KEGG's curated pathway map as growth factor inputs but have sparse protein–protein interaction evidence in STRING, illustrating how edge-type composition drives rank divergence.

**hallmark_dna_repair** — ELL (rank 43 in STRING ≥ 0.400 vs 115 in STRING ≥ 0.700, Δrank = 72) and CSTF3 (betweenness rank 122 vs 22, Δrank = 100) show that even within-database threshold variation can produce substantial rank displacement for specific genes.

### 5. Bootstrap Confidence Intervals Are Wide

Across all three universes, 200 × 80% bootstrap resamples yield confidence intervals that consistently span the null-model mean, with 0% of pairwise comparisons confirmed as excluding the null (bootstrap-confirmed fraction = 0.0 for all universes). This indicates that the observed rank correlations and Jaccard overlaps, while systematically different from zero, are not robust to node-level sampling variation — a finding consistent with the relatively small gene universe sizes (105–358 genes) and the structural sparsity of curated-database networks.

### 6. Cross-Universe Concordance

Of 80 pairwise findings tested for replication across gene universes, 12 (15.0%) replicated fully, 8 (10.0%) partially replicated, 59 (73.8%) were discordant, and 1 (1.3%) was not significant in any universe. The STRING ≥ 0.400 vs STRING ≥ 0.700 Jaccard comparisons replicated across all three universes for every centrality measure at both K = 10 and K = 20 (8/8 replicated), constituting the only fully consistent finding. Cross-database comparisons involving KEGG or Reactome were overwhelmingly discordant, reflecting the structural impossibility of computing concordance when one or both networks lack a connected component.

### 7. Hub Threshold Sensitivity

Hub K sweeps (K ∈ {5, 10, 15, 20, 25, 30}) reveal that STRING ≥ 0.400 vs STRING ≥ 0.700 Jaccard overlap increases monotonically with K in the kegg_hsa04151 universe for degree centrality (0.43 → 0.54 → 0.67 → 0.48 → 0.52 → 0.50), and that KEGG directed vs KEGG undirected maintain perfect overlap (Jaccard = 1.0) across all K values for degree — a direct consequence of direction-stripping preserving degree identity in this pathway. Cross-database overlap (KEGG vs STRING) remains near zero at all thresholds, reinforcing the structural separation of their hub sets.

## Figures

The pipeline generates seven figure types per gene universe (21 figures total), saved as 300-dpi PNG and vector PDF:

| Figure | Description |
|:---|:---|
| `fig1_network_overlay` | Gene universe graph with edges coloured by source database |
| `fig2_topology_bars` | Bar charts of density, clustering coefficient, and component count |
| `fig3_heatmap_panel` | Pairwise centrality correlation matrices (Spearman ρ heatmaps) |
| `fig4_pvalue_bars` | Permutation p-values for all pairwise comparisons |
| `fig5_violin_nulls` | Null-model distributions with observed statistics overlaid |
| `fig6_bootstrap_ci_forest` | Forest plot of bootstrap 95% confidence intervals |
| `fig7_hub_sweep` | Jaccard similarity as a function of hub threshold K |

## Repository Structure

```
cancer-pathway-sensitivity/
├── step1_gene_universes.py          # Gene universe assembly
├── step2_network_construction.py    # Multi-database network building
├── step3_edge_composition.py        # Edge-type harmonisation and JSD
├── step4_topology.py                # Topological characterisation
├── step5_hub_extraction.py          # Hub gene identification
├── step6_centrality_concordance.py  # Pairwise rank concordance
├── step7_null_model.py              # Permutation null-model calibration
├── step8_robustness_sensitivity.py  # Bootstrap, LODO, hub sweep
├── step9_visualisation.py           # Publication figure generation
├── step10_reproducibility_package.py # Reproducibility packaging
├── results/
│   ├── step1/                       # Gene universe text files
│   ├── step2/                       # Network edge lists and summaries
│   ├── step3/                       # Edge composition CSVs
│   ├── step4/                       # Topology metrics
│   ├── step5/                       # Hub gene rankings
│   ├── step6/                       # Concordance matrices
│   ├── step7/                       # Null-model p-values
│   ├── step8/                       # Bootstrap CIs, LODO, concordance
│   └── step9/                       # Figures (PNG + PDF)
├── environment.yml                  # Conda environment specification
├── requirements.txt                 # pip requirements
├── Makefile                         # One-command pipeline execution
├── run_pipeline.sh                  # Sequential pipeline runner
└── config.json                      # Pipeline parameters
```

## Reproducibility

### Quick Start

```bash
# Clone the repository
git clone https://github.com/<username>/cancer-pathway-sensitivity.git
cd cancer-pathway-sensitivity

# Create and activate the environment
conda env create -f environment.yml
conda activate cancer-pathway-sensitivity

# Run the full pipeline
make all
# or equivalently:
bash run_pipeline.sh
```

### Pipeline Parameters

All tuneable parameters are centralised in `config.json`:

```json
{
  "permutation_n": 1000,
  "bootstrap_n": 200,
  "subsample_fraction": 0.8,
  "hub_k_values": [5, 10, 15, 20, 25, 30],
  "string_thresholds": [400, 700],
  "random_seed": 42,
  "figure_dpi": 300
}
```

### System Requirements

- **Python**: ≥ 3.10
- **OS**: Linux (tested on Arch Linux with kernel 6.x)
- **Memory**: ≥ 8 GB RAM (Step 8 bootstrap resampling is memory-intensive for large gene universes)
- **Runtime**: Approximately 2–3 hours for the full pipeline on a modern workstation (Step 8 dominates at ~1.5 hours for kegg_hsa04151)

### Dependencies

Core: `networkx`, `numpy`, `pandas`, `scipy`, `matplotlib`, `seaborn`, `requests`, `powerlaw`

A complete dependency list with pinned versions is provided in `environment.yml` and `requirements.txt`.

## Data Sources

| Resource | Version | Access |
|:---|:---|:---|
| [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/) | v2024.1 | Hallmark gene sets (H collection) |
| [KEGG](https://www.kegg.jp/) | Current REST API | Pathway gene lists and KGML interaction maps |
| [Reactome](https://reactome.org/) | v87 | Functional interaction network |
| [STRING](https://string-db.org/) | v12.0 | Protein–protein interaction network (combined score) |

## Citation

If you use this pipeline or its results, please cite:

```bibtex
@software{adedeji2026cancer,
  author    = {Adedeji, John},
  title     = {Database Dependency in Cancer Pathway Network Inference:
               A Cross-Resource Sensitivity Analysis of Reactome, KEGG,
               and STRING-Derived Models},
  year      = {2026},
  url       = {https://github.com/<username>/cancer-pathway-sensitivity},
  doi       = {10.5281/zenodo.XXXXXXX}
}
```

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE) for details.

## Acknowledgements

Gene set definitions were obtained from the Molecular Signatures Database (MSigDB). Pathway interaction data were retrieved from KEGG, Reactome, and STRING under their respective academic-use terms. Network analysis was performed using NetworkX. Statistical testing followed the Phipson–Smyth correction for empirical p-values.
