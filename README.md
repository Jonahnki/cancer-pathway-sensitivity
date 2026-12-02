# Database Dependency in Cancer Pathway Network Inference: A Cross-Resource Sensitivity Analysis of Reactome, KEGG, and STRING-Derived Models

## Reproducibility Package

**Authors:** John Adedeji
**Generated:** 2026-12-02 22:18 UTC

### Overview

This package contains all scripts, data, and results needed to reproduce
the analyses in the manuscript.  The pipeline has 10 steps:

| Step | Description | Script |
|------|-------------|--------|
| 1 | Gene Universe Construction | `scripts/step1_gene_universe_construction.py` |
| 2 | Network Reconstruction | `scripts/step2_network_reconstruction.py` |
| 3 | Edge-Type Composition Audit | `scripts/step3_edge_composition_audit.py` |
| 4 | Topology Computation | `scripts/step4_topology_computation.py` |
| 5 | Centrality Ranking | `scripts/step5_centrality_ranking.py` |
| 6 | Cross-Database Comparison | `scripts/step6_cross_database_comparison.py` |
| 7 | Statistical Null Model | `scripts/step7_statistical_null_model.py` |
| 8 | Robustness & Sensitivity | `scripts/step8_robustness_sensitivity.py` |
| 9 | Visualisation | `scripts/step9_visualisation.py` |
| 10 | Reproducibility Package | `scripts/step10_reproducibility_package.py` |

### Three Gene Universes

- **PI3K/AKT/mTOR** (MSigDB Hallmark, 105 genes)
- **KEGG hsa04151** (PI3K-Akt signalling, 358 genes)
- **DNA Repair** (MSigDB Hallmark, 150 genes)

### Five Database-Derived Networks (per universe)

1. Reactome (undirected)
2. KEGG directed
3. KEGG undirected
4. STRING combined_score >= 0.400
5. STRING combined_score >= 0.700

### Quick Start

```bash
# 1. Create environment
conda env create -f environment.yml
conda activate cancer-network-sensitivity

# 2. Run full pipeline
make all
# or: bash run_pipeline.sh
```

### Verifying Results

```bash
# Check file integrity
sha256sum -c results/checksums.sha256
```

### License

Code: MIT License
Data: CC-BY 4.0

### Citation

If you use this package, please cite:

> John Adedeji. "Database Dependency in Cancer Pathway Network Inference: A Cross-Resource Sensitivity Analysis of Reactome, KEGG, and STRING-Derived Models." (2026).
