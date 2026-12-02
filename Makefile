# Makefile for Cancer Pathway Network Sensitivity Pipeline
# Run: make all

PYTHON ?= python3
RESULTS ?= results

UNIVERSES = hallmark_pi3k kegg_hsa04151 hallmark_dna_repair
UNIV_FILES = gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \
             gene_universes/gene_universe_kegg_hsa04151.txt \
             gene_universes/gene_universe_hallmark_dna_repair.txt

STEP2_DIRS = $(addprefix $(RESULTS)/step2/,$(UNIVERSES))
STEP5_DIRS = $(addprefix $(RESULTS)/step5/,$(UNIVERSES))
STEP6_DIRS = $(addprefix $(RESULTS)/step6/,$(UNIVERSES))

.PHONY: all clean step1 step2 step3 step4 step5 step6 step7 step8 step9

all: step1 step2 step3 step4 step5 step6 step7 step8 step9
	@echo "Pipeline complete."

step1:
	$(PYTHON) scripts/step1_gene_universe_construction.py \
		--outdir $(RESULTS)/step1

step2: step1
	$(PYTHON) scripts/step2_network_reconstruction.py \
		--universe-name $(UNIVERSES) \
		--universe-file $(UNIV_FILES) \
		--outdir $(RESULTS)/step2

step3: step2
	$(PYTHON) scripts/step3_edge_composition_audit.py \
		--step2-dir $(STEP2_DIRS) \
		--universe-name $(UNIVERSES) \
		--outdir $(RESULTS)/step3

step4: step2
	$(PYTHON) scripts/step4_topology_computation.py \
		--step2-dir $(STEP2_DIRS) \
		--universe-name $(UNIVERSES) \
		--universe-file $(UNIV_FILES) \
		--outdir $(RESULTS)/step4

step5: step2
	$(PYTHON) scripts/step5_centrality_ranking.py \
		--step2-dir $(STEP2_DIRS) \
		--universe-name $(UNIVERSES) \
		--universe-file $(UNIV_FILES) \
		--outdir $(RESULTS)/step5

step6: step2 step5
	$(PYTHON) scripts/step6_cross_database_comparison.py \
		--step2-dir $(STEP2_DIRS) \
		--step5-dir $(STEP5_DIRS) \
		--universe-name $(UNIVERSES) \
		--universe-file $(UNIV_FILES) \
		--outdir $(RESULTS)/step6

step7: step2 step6
	$(PYTHON) scripts/step7_statistical_null_model.py \
		--step2-dir $(STEP2_DIRS) \
		--step6-dir $(STEP6_DIRS) \
		--universe-name $(UNIVERSES) \
		--universe-file $(UNIV_FILES) \
		--outdir $(RESULTS)/step7

step8: step2 step5 step6 step7
	$(PYTHON) scripts/step8_robustness_sensitivity.py \
		--step2-dir $(STEP2_DIRS) \
		--step5-dir $(STEP5_DIRS) \
		--step6-dir $(STEP6_DIRS) \
		--step7-dir $(RESULTS)/step7 \
		--universe-name $(UNIVERSES) \
		--universe-file $(UNIV_FILES) \
		--outdir $(RESULTS)/step8

step9: step2 step4 step5 step6 step7 step8
	$(PYTHON) scripts/step9_visualisation.py \
		--step2-dir $(STEP2_DIRS) \
		--step4-dir $(RESULTS)/step4 \
		--step5-dir $(STEP5_DIRS) \
		--step6-dir $(STEP6_DIRS) \
		--step7-dir $(RESULTS)/step7 \
		--step8-dir $(RESULTS)/step8 \
		--universe-name $(UNIVERSES) \
		--universe-file $(UNIV_FILES) \
		--outdir $(RESULTS)/step9_figures

clean:
	rm -rf $(RESULTS)
