#!/usr/bin/env bash
# run_pipeline.sh — Run the full 10-step pipeline sequentially
set -euo pipefail

PYTHON="${PYTHON:-python3}"
RESULTS="${RESULTS:-results}"

UNIVERSES="hallmark_pi3k kegg_hsa04151 hallmark_dna_repair"
UNIV_FILES="gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \
            gene_universes/gene_universe_kegg_hsa04151.txt \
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
$PYTHON scripts/step2_network_reconstruction.py \
    --universe-name $UNIVERSES \
    --universe-file $UNIV_FILES \
    --outdir $RESULTS/step2

echo "=== Step 3: Edge Composition Audit ==="
$PYTHON scripts/step3_edge_composition_audit.py \
    --step2-dir $S2_DIRS \
    --universe-name $UNIVERSES \
    --outdir $RESULTS/step3

echo "=== Step 4: Topology Computation ==="
$PYTHON scripts/step4_topology_computation.py \
    --step2-dir $S2_DIRS \
    --universe-name $UNIVERSES \
    --universe-file $UNIV_FILES \
    --outdir $RESULTS/step4

echo "=== Step 5: Centrality Ranking ==="
$PYTHON scripts/step5_centrality_ranking.py \
    --step2-dir $S2_DIRS \
    --universe-name $UNIVERSES \
    --universe-file $UNIV_FILES \
    --outdir $RESULTS/step5

echo "=== Step 6: Cross-Database Comparison ==="
$PYTHON scripts/step6_cross_database_comparison.py \
    --step2-dir $S2_DIRS \
    --step5-dir $S5_DIRS \
    --universe-name $UNIVERSES \
    --universe-file $UNIV_FILES \
    --outdir $RESULTS/step6

echo "=== Step 7: Statistical Null Model ==="
$PYTHON scripts/step7_statistical_null_model.py \
    --step2-dir $S2_DIRS \
    --step6-dir $S6_DIRS \
    --universe-name $UNIVERSES \
    --universe-file $UNIV_FILES \
    --outdir $RESULTS/step7

echo "=== Step 8: Robustness & Sensitivity ==="
$PYTHON scripts/step8_robustness_sensitivity.py \
    --step2-dir $S2_DIRS \
    --step5-dir $S5_DIRS \
    --step6-dir $S6_DIRS \
    --step7-dir $RESULTS/step7 \
    --universe-name $UNIVERSES \
    --universe-file $UNIV_FILES \
    --outdir $RESULTS/step8

echo "=== Step 9: Visualisation ==="
$PYTHON scripts/step9_visualisation.py \
    --step2-dir $S2_DIRS \
    --step4-dir $RESULTS/step4 \
    --step5-dir $S5_DIRS \
    --step6-dir $S6_DIRS \
    --step7-dir $RESULTS/step7 \
    --step8-dir $RESULTS/step8 \
    --universe-name $UNIVERSES \
    --universe-file $UNIV_FILES \
    --outdir $RESULTS/step9_figures

echo ""
echo "=== Pipeline complete. ==="
echo "Results in: $RESULTS/"
echo "Figures in: $RESULTS/step9_figures/"
