#!/usr/bin/env python3
"""
Step 10 · Reproducibility Package Builder
============================================
Cross-Resource Sensitivity Analysis Pipeline — Step 10 of 10

Assembles a complete, archived reproducibility package for the
manuscript:

  "Database Dependency in Cancer Pathway Network Inference:
   A Cross-Resource Sensitivity Analysis of Reactome, KEGG,
   and STRING-Derived Models"

Package contents:
  reproducibility_package/
  ├── README.md                    — overview, citation, quick-start
  ├── environment.yml              — conda environment spec
  ├── requirements.txt             — pip requirements
  ├── Makefile                     — one-command full pipeline runner
  ├── run_pipeline.sh              — shell script alternative to Make
  ├── config.json                  — all parameters, paths, seeds
  ├── scripts/
  │   ├── step1_gene_universe_construction.py
  │   ├── step2_network_reconstruction.py
  │   ├── step3_edge_composition_audit.py
  │   ├── step4_topology_computation.py
  │   ├── step5_centrality_ranking.py
  │   ├── step6_cross_database_comparison.py
  │   ├── step7_statistical_null_model.py
  │   ├── step8_robustness_sensitivity.py
  │   ├── step9_visualisation.py
  │   └── step10_reproducibility_package.py
  ├── results/                     — committed summary CSVs + figures
  │   ├── step1/ … step9_figures/
  │   └── checksums.sha256
  ├── gene_universes/              — Step 1 gene-list .txt files
  └── MANIFEST.md                  — file listing with descriptions

Also generates:
  - SHA-256 checksums for every output file
  - A config.json capturing all parameters, random seeds, software
    versions, and file paths used in the run
  - Zenodo-compatible .zenodo.json metadata

Usage:
  python step10_reproducibility_package.py \\
      --pipeline-dir ~/cmn \\
      --results-dir  ~/cmn/results \\
      --outdir       ~/cmn/reproducibility_package \\
      --title "Database Dependency in Cancer Pathway Network Inference" \\
      --authors "John Adedeji"

  # To create a tar.gz archive:
  python step10_reproducibility_package.py \\
      --pipeline-dir ~/cmn \\
      --results-dir  ~/cmn/results \\
      --outdir       ~/cmn/reproducibility_package \\
      --archive

Requires: pip install pyyaml  (optional, for YAML generation)
"""

import argparse, hashlib, json, logging, os, shutil, sys
from datetime import datetime, timezone
from pathlib import Path
import tarfile

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S")
log = logging.getLogger("step10")


# ── Constants ─────────────────────────────────────────────────────────

SCRIPT_MAP = {
    "step1_gene_universe_construction.py":  "step1_gene_universes",
    "step2_network_reconstruction.py":      "step2_network_reconstruction",
    "step3_edge_composition_audit.py":      "step3_edge_composition",
    "step4_topology_computation.py":        "step4_topology",
    "step5_centrality_ranking.py":          "step5_centrality",
    "step6_cross_database_comparison.py":   "step6_cross_database",
    "step7_statistical_null_model.py":      "step7_null_model",
    "step8_robustness_sensitivity.py":      "step8_robustness",
    "step9_visualisation.py":              "step9_visualisation",
    "step10_reproducibility_package.py":   "step10_reproducibility",
}

# Also try flat layout (scripts directly in pipeline dir)
FLAT_SCRIPT_NAMES = list(SCRIPT_MAP.keys())

UNIVERSE_FILES = [
    "gene_universe_hallmark_pi3k_akt_mtor.txt",
    "gene_universe_kegg_hsa04151.txt",
    "gene_universe_hallmark_dna_repair.txt",
]

RESULT_STEPS = [
    "step1", "step2", "step3", "step4", "step5",
    "step6", "step7", "step8", "step9_figures",
]

PYTHON_DEPS = [
    "networkx>=3.0",
    "pandas>=2.0",
    "numpy>=1.24",
    "scipy>=1.10",
    "matplotlib>=3.7",
    "seaborn>=0.12",
    "netrd>=0.3",
    "requests>=2.28",
]


# ── Helpers ───────────────────────────────────────────────────────────

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def copy_file(src: Path, dst: Path):
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(str(src), str(dst))


def find_script(pipeline_dir: Path, script_name: str, subdir: str) -> Path:
    """Find a script in either nested or flat layout."""
    # Nested: pipeline_dir/step1_gene_universes/step1_gene_universe_construction.py
    nested = pipeline_dir / subdir / script_name
    if nested.exists():
        return nested
    # Flat: pipeline_dir/step1_gene_universe_construction.py
    flat = pipeline_dir / script_name
    if flat.exists():
        return flat
    return None


# ── Package builders ──────────────────────────────────────────────────

def build_readme(outdir: Path, title: str, authors: str):
    readme = f"""# {title}

## Reproducibility Package

**Authors:** {authors}
**Generated:** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}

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

> {authors}. "{title}." (2026).
"""
    (outdir / "README.md").write_text(readme)
    log.info("  → README.md")


def build_environment_yml(outdir: Path):
    yml = """name: cancer-network-sensitivity
channels:
  - conda-forge
  - defaults
dependencies:
  - python=3.11
  - pip
  - pip:
"""
    for dep in PYTHON_DEPS:
        yml += f"    - {dep}\n"

    (outdir / "environment.yml").write_text(yml)
    log.info("  → environment.yml")


def build_requirements_txt(outdir: Path):
    (outdir / "requirements.txt").write_text("\n".join(PYTHON_DEPS) + "\n")
    log.info("  → requirements.txt")


def build_makefile(outdir: Path):
    makefile = """# Makefile for Cancer Pathway Network Sensitivity Pipeline
# Run: make all

PYTHON ?= python3
RESULTS ?= results

UNIVERSES = hallmark_pi3k kegg_hsa04151 hallmark_dna_repair
UNIV_FILES = gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
             gene_universes/gene_universe_kegg_hsa04151.txt \\
             gene_universes/gene_universe_hallmark_dna_repair.txt

STEP2_DIRS = $(addprefix $(RESULTS)/step2/,$(UNIVERSES))
STEP5_DIRS = $(addprefix $(RESULTS)/step5/,$(UNIVERSES))
STEP6_DIRS = $(addprefix $(RESULTS)/step6/,$(UNIVERSES))

.PHONY: all clean step1 step2 step3 step4 step5 step6 step7 step8 step9

all: step1 step2 step3 step4 step5 step6 step7 step8 step9
\t@echo "Pipeline complete."

step1:
\t$(PYTHON) scripts/step1_gene_universe_construction.py \\
\t\t--outdir $(RESULTS)/step1

step2: step1
\t$(PYTHON) scripts/step2_network_reconstruction.py \\
\t\t--universe-name $(UNIVERSES) \\
\t\t--universe-file $(UNIV_FILES) \\
\t\t--outdir $(RESULTS)/step2

step3: step2
\t$(PYTHON) scripts/step3_edge_composition_audit.py \\
\t\t--step2-dir $(STEP2_DIRS) \\
\t\t--universe-name $(UNIVERSES) \\
\t\t--outdir $(RESULTS)/step3

step4: step2
\t$(PYTHON) scripts/step4_topology_computation.py \\
\t\t--step2-dir $(STEP2_DIRS) \\
\t\t--universe-name $(UNIVERSES) \\
\t\t--universe-file $(UNIV_FILES) \\
\t\t--outdir $(RESULTS)/step4

step5: step2
\t$(PYTHON) scripts/step5_centrality_ranking.py \\
\t\t--step2-dir $(STEP2_DIRS) \\
\t\t--universe-name $(UNIVERSES) \\
\t\t--universe-file $(UNIV_FILES) \\
\t\t--outdir $(RESULTS)/step5

step6: step2 step5
\t$(PYTHON) scripts/step6_cross_database_comparison.py \\
\t\t--step2-dir $(STEP2_DIRS) \\
\t\t--step5-dir $(STEP5_DIRS) \\
\t\t--universe-name $(UNIVERSES) \\
\t\t--universe-file $(UNIV_FILES) \\
\t\t--outdir $(RESULTS)/step6

step7: step2 step6
\t$(PYTHON) scripts/step7_statistical_null_model.py \\
\t\t--step2-dir $(STEP2_DIRS) \\
\t\t--step6-dir $(STEP6_DIRS) \\
\t\t--universe-name $(UNIVERSES) \\
\t\t--universe-file $(UNIV_FILES) \\
\t\t--outdir $(RESULTS)/step7

step8: step2 step5 step6 step7
\t$(PYTHON) scripts/step8_robustness_sensitivity.py \\
\t\t--step2-dir $(STEP2_DIRS) \\
\t\t--step5-dir $(STEP5_DIRS) \\
\t\t--step6-dir $(STEP6_DIRS) \\
\t\t--step7-dir $(RESULTS)/step7 \\
\t\t--universe-name $(UNIVERSES) \\
\t\t--universe-file $(UNIV_FILES) \\
\t\t--outdir $(RESULTS)/step8

step9: step2 step4 step5 step6 step7 step8
\t$(PYTHON) scripts/step9_visualisation.py \\
\t\t--step2-dir $(STEP2_DIRS) \\
\t\t--step4-dir $(RESULTS)/step4 \\
\t\t--step5-dir $(STEP5_DIRS) \\
\t\t--step6-dir $(STEP6_DIRS) \\
\t\t--step7-dir $(RESULTS)/step7 \\
\t\t--step8-dir $(RESULTS)/step8 \\
\t\t--universe-name $(UNIVERSES) \\
\t\t--universe-file $(UNIV_FILES) \\
\t\t--outdir $(RESULTS)/step9_figures

clean:
\trm -rf $(RESULTS)
"""
    (outdir / "Makefile").write_text(makefile)
    log.info("  → Makefile")


def build_run_script(outdir: Path):
    script = """#!/usr/bin/env bash
# run_pipeline.sh — Run the full 10-step pipeline sequentially
set -euo pipefail

PYTHON="${PYTHON:-python3}"
RESULTS="${RESULTS:-results}"

UNIVERSES="hallmark_pi3k kegg_hsa04151 hallmark_dna_repair"
UNIV_FILES="gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
            gene_universes/gene_universe_kegg_hsa04151.txt \\
            gene_universes/gene_universe_hallmark_dna_repair.txt"

S2_DIRS=""
S5_DIRS=""
S6_DIRS=""
for u in $UNIVERSES; do
    S2_DIRS="$S2_DIRS $RESULTS/step2/$u"
    S5_DIRS="$S5_DIRS $RESULTS/step5/$u"
    S6_DIRS="$S6_DIRS $RESULTS/step6/$u"
done

echo "=== Step 1: Gene Universe Construction ==="
$PYTHON scripts/step1_gene_universe_construction.py --outdir $RESULTS/step1

echo "=== Step 2: Network Reconstruction ==="
$PYTHON scripts/step2_network_reconstruction.py \\
    --universe-name $UNIVERSES \\
    --universe-file $UNIV_FILES \\
    --outdir $RESULTS/step2

echo "=== Step 3: Edge Composition Audit ==="
$PYTHON scripts/step3_edge_composition_audit.py \\
    --step2-dir $S2_DIRS \\
    --universe-name $UNIVERSES \\
    --outdir $RESULTS/step3

echo "=== Step 4: Topology Computation ==="
$PYTHON scripts/step4_topology_computation.py \\
    --step2-dir $S2_DIRS \\
    --universe-name $UNIVERSES \\
    --universe-file $UNIV_FILES \\
    --outdir $RESULTS/step4

echo "=== Step 5: Centrality Ranking ==="
$PYTHON scripts/step5_centrality_ranking.py \\
    --step2-dir $S2_DIRS \\
    --universe-name $UNIVERSES \\
    --universe-file $UNIV_FILES \\
    --outdir $RESULTS/step5

echo "=== Step 6: Cross-Database Comparison ==="
$PYTHON scripts/step6_cross_database_comparison.py \\
    --step2-dir $S2_DIRS \\
    --step5-dir $S5_DIRS \\
    --universe-name $UNIVERSES \\
    --universe-file $UNIV_FILES \\
    --outdir $RESULTS/step6

echo "=== Step 7: Statistical Null Model ==="
$PYTHON scripts/step7_statistical_null_model.py \\
    --step2-dir $S2_DIRS \\
    --step6-dir $S6_DIRS \\
    --universe-name $UNIVERSES \\
    --universe-file $UNIV_FILES \\
    --outdir $RESULTS/step7

echo "=== Step 8: Robustness & Sensitivity ==="
$PYTHON scripts/step8_robustness_sensitivity.py \\
    --step2-dir $S2_DIRS \\
    --step5-dir $S5_DIRS \\
    --step6-dir $S6_DIRS \\
    --step7-dir $RESULTS/step7 \\
    --universe-name $UNIVERSES \\
    --universe-file $UNIV_FILES \\
    --outdir $RESULTS/step8

echo "=== Step 9: Visualisation ==="
$PYTHON scripts/step9_visualisation.py \\
    --step2-dir $S2_DIRS \\
    --step4-dir $RESULTS/step4 \\
    --step5-dir $S5_DIRS \\
    --step6-dir $S6_DIRS \\
    --step7-dir $RESULTS/step7 \\
    --step8-dir $RESULTS/step8 \\
    --universe-name $UNIVERSES \\
    --universe-file $UNIV_FILES \\
    --outdir $RESULTS/step9_figures

echo ""
echo "=== Pipeline complete. ==="
echo "Results in: $RESULTS/"
echo "Figures in: $RESULTS/step9_figures/"
"""
    p = outdir / "run_pipeline.sh"
    p.write_text(script)
    p.chmod(0o755)
    log.info("  → run_pipeline.sh")


def build_config(outdir: Path, pipeline_dir: Path, results_dir: Path,
                 title: str, authors: str):
    config = {
        "title": title,
        "authors": authors,
        "pipeline_version": "1.0.0",
        "generated": datetime.now(timezone.utc).isoformat(),
        "parameters": {
            "gene_universes": {
                "hallmark_pi3k": {
                    "source": "MSigDB Hallmark PI3K/AKT/mTOR signalling",
                    "file": "gene_universe_hallmark_pi3k_akt_mtor.txt",
                    "n_genes": 105,
                },
                "kegg_hsa04151": {
                    "source": "KEGG hsa04151 PI3K-Akt signalling pathway",
                    "file": "gene_universe_kegg_hsa04151.txt",
                    "n_genes": 358,
                },
                "hallmark_dna_repair": {
                    "source": "MSigDB Hallmark DNA Repair",
                    "file": "gene_universe_hallmark_dna_repair.txt",
                    "n_genes": 150,
                },
            },
            "databases": [
                "Reactome (undirected)",
                "KEGG directed",
                "KEGG undirected",
                "STRING combined_score >= 0.400",
                "STRING combined_score >= 0.700",
            ],
            "step6": {
                "structural_metrics": ["DeltaCon", "portrait divergence"],
                "rank_correlation": ["Spearman rho", "Kendall tau-b"],
                "hub_overlap_K": [10, 20],
                "centrality_measures": ["degree", "betweenness",
                                        "eigenvector", "pagerank"],
            },
            "step7": {
                "n_permutations": 1000,
                "null_models": [
                    "degree-preserving rewiring (structural)",
                    "degree-preserving rewiring (centrality)",
                    "label-shuffling (Jaccard)",
                ],
                "p_value_correction": "Phipson-Smyth two-tailed",
            },
            "step8": {
                "n_bootstrap": 200,
                "subsample_fraction": 0.80,
                "hub_k_sweep": [5, 10, 15, 20, 25, 30],
                "random_seed": 42,
            },
        },
        "software": {
            "python": sys.version,
            "dependencies": PYTHON_DEPS,
        },
    }

    with open(outdir / "config.json", "w") as f:
        json.dump(config, f, indent=2)
    log.info("  → config.json")


def build_zenodo_json(outdir: Path, title: str, authors: str):
    """Generate Zenodo-compatible metadata."""
    author_list = [a.strip() for a in authors.split(",")]
    creators = [{"name": a} for a in author_list]

    meta = {
        "title": f"Reproducibility Package: {title}",
        "description": (
            "Complete reproducibility package for the cross-resource "
            "sensitivity analysis of cancer pathway network inference "
            "across Reactome, KEGG, and STRING databases. Contains all "
            "scripts (Steps 1–10), results, figures, and configuration."
        ),
        "creators": creators,
        "upload_type": "dataset",
        "access_right": "open",
        "license": "CC-BY-4.0",
        "keywords": [
            "cancer pathway networks",
            "database sensitivity",
            "network inference",
            "Reactome", "KEGG", "STRING",
            "computational oncology",
            "reproducibility",
        ],
        "related_identifiers": [],
        "version": "1.0.0",
    }

    with open(outdir / ".zenodo.json", "w") as f:
        json.dump(meta, f, indent=2)
    log.info("  → .zenodo.json")


def copy_scripts(pipeline_dir: Path, outdir: Path):
    """Copy all pipeline scripts into scripts/ subdirectory."""
    scripts_dir = outdir / "scripts"
    scripts_dir.mkdir(parents=True, exist_ok=True)

    copied = 0
    for script_name, subdir in SCRIPT_MAP.items():
        src = find_script(pipeline_dir, script_name, subdir)
        if src is not None:
            copy_file(src, scripts_dir / script_name)
            copied += 1
            log.info("    %s", script_name)
        else:
            log.warning("    MISSING: %s (looked in %s/ and flat)",
                        script_name, subdir)

    log.info("  → scripts/ (%d scripts)", copied)
    return copied


def copy_gene_universes(results_dir: Path, outdir: Path):
    """Copy gene universe files."""
    gu_dir = outdir / "gene_universes"
    gu_dir.mkdir(parents=True, exist_ok=True)

    step1_dir = results_dir / "step1"
    copied = 0
    for fname in UNIVERSE_FILES:
        src = step1_dir / fname
        if src.exists():
            copy_file(src, gu_dir / fname)
            copied += 1

    log.info("  → gene_universes/ (%d files)", copied)
    return copied


def copy_results(results_dir: Path, outdir: Path):
    """Copy committed result files (CSVs, JSONs, figures)."""
    res_out = outdir / "results"
    res_out.mkdir(parents=True, exist_ok=True)

    copied = 0
    for step in RESULT_STEPS:
        step_dir = results_dir / step
        if not step_dir.exists():
            log.info("    %s/ — not found, skipping", step)
            continue

        for root, dirs, files in os.walk(step_dir):
            for f in files:
                src = Path(root) / f
                rel = src.relative_to(results_dir)
                dst = res_out / rel
                copy_file(src, dst)
                copied += 1

    log.info("  → results/ (%d files)", copied)
    return copied


def generate_checksums(outdir: Path):
    """Generate SHA-256 checksums for all result files."""
    results_dir = outdir / "results"
    if not results_dir.exists():
        return

    lines = []
    for root, dirs, files in os.walk(results_dir):
        for f in sorted(files):
            p = Path(root) / f
            h = sha256_file(p)
            rel = p.relative_to(outdir)
            lines.append(f"{h}  {rel}")

    checksum_path = results_dir / "checksums.sha256"
    checksum_path.write_text("\n".join(lines) + "\n")
    log.info("  → results/checksums.sha256 (%d files)", len(lines))


def build_manifest(outdir: Path):
    """Generate MANIFEST.md listing all files."""
    lines = ["# MANIFEST\n",
             "Complete file listing for the reproducibility package.\n",
             "| Path | Size | SHA-256 (first 16) |",
             "|------|------|-------------------|"]

    for root, dirs, files in os.walk(outdir):
        dirs.sort()
        for f in sorted(files):
            p = Path(root) / f
            rel = p.relative_to(outdir)
            size = p.stat().st_size
            h = sha256_file(p)[:16]
            if size < 1024:
                size_str = f"{size} B"
            elif size < 1024 * 1024:
                size_str = f"{size / 1024:.1f} KB"
            else:
                size_str = f"{size / (1024 * 1024):.1f} MB"
            lines.append(f"| `{rel}` | {size_str} | `{h}…` |")

    (outdir / "MANIFEST.md").write_text("\n".join(lines) + "\n")
    log.info("  → MANIFEST.md")


def create_archive(outdir: Path):
    """Create a tar.gz archive of the package."""
    archive_name = outdir.name + ".tar.gz"
    archive_path = outdir.parent / archive_name

    with tarfile.open(str(archive_path), "w:gz") as tar:
        tar.add(str(outdir), arcname=outdir.name)

    size_mb = archive_path.stat().st_size / (1024 * 1024)
    log.info("  → %s (%.1f MB)", archive_path, size_mb)
    return archive_path


# ── CLI ───────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Step 10 · Reproducibility Package Builder")

    ap.add_argument("--pipeline-dir", type=str, required=True,
                    help="Root directory containing pipeline scripts")
    ap.add_argument("--results-dir", type=str, required=True,
                    help="Root directory containing all step results")
    ap.add_argument("--outdir", type=str,
                    default="./reproducibility_package",
                    help="Output directory for the package")
    ap.add_argument("--title", type=str,
                    default="Database Dependency in Cancer Pathway Network "
                            "Inference: A Cross-Resource Sensitivity Analysis "
                            "of Reactome, KEGG, and STRING-Derived Models")
    ap.add_argument("--authors", type=str,
                    default="John Adedeji")
    ap.add_argument("--archive", action="store_true",
                    help="Also create a .tar.gz archive")

    args = ap.parse_args()

    pipeline_dir = Path(args.pipeline_dir)
    results_dir = Path(args.results_dir)
    outdir = Path(args.outdir)

    if outdir.exists():
        log.warning("Output directory exists — files will be overwritten")
    outdir.mkdir(parents=True, exist_ok=True)

    log.info("=" * 60)
    log.info("Building reproducibility package")
    log.info("  Pipeline: %s", pipeline_dir)
    log.info("  Results:  %s", results_dir)
    log.info("  Output:   %s", outdir)
    log.info("=" * 60)

    # ── Metadata files ────────────────────────────────────────────
    log.info("Generating metadata files …")
    build_readme(outdir, args.title, args.authors)
    build_environment_yml(outdir)
    build_requirements_txt(outdir)
    build_makefile(outdir)
    build_run_script(outdir)
    build_config(outdir, pipeline_dir, results_dir, args.title, args.authors)
    build_zenodo_json(outdir, args.title, args.authors)

    # ── Copy scripts ──────────────────────────────────────────────
    log.info("Copying pipeline scripts …")
    n_scripts = copy_scripts(pipeline_dir, outdir)

    # ── Copy gene universes ───────────────────────────────────────
    log.info("Copying gene universe files …")
    n_gu = copy_gene_universes(results_dir, outdir)

    # ── Copy results ──────────────────────────────────────────────
    log.info("Copying result files …")
    n_results = copy_results(results_dir, outdir)

    # ── Checksums ─────────────────────────────────────────────────
    log.info("Generating checksums …")
    generate_checksums(outdir)

    # ── Manifest ──────────────────────────────────────────────────
    log.info("Building manifest …")
    build_manifest(outdir)

    # ── Archive ───────────────────────────────────────────────────
    if args.archive:
        log.info("Creating archive …")
        create_archive(outdir)

    # ── Summary ───────────────────────────────────────────────────
    log.info("=" * 60)
    log.info("Step 10 complete.")
    log.info("  Scripts: %d", n_scripts)
    log.info("  Gene universes: %d", n_gu)
    log.info("  Result files: %d", n_results)
    log.info("  Package: %s", outdir)
    log.info("=" * 60)


if __name__ == "__main__":
    main()
