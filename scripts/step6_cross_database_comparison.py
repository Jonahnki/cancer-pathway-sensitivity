#!/usr/bin/env python3
"""
Step 6 · Cross-Database Comparison Framework
==============================================
Cross-Resource Sensitivity Analysis Pipeline — Step 6 of 10

Three complementary comparison approaches applied to every database
pair for each gene universe:

  1. **Structural distance**  — DeltaCon + portrait divergence (netrd)
  2. **Centrality rank correlation** — Spearman ρ + Kendall τ-b per
     centrality measure per database pair (from Step 5 output)
  3. **Hub-set overlap** — Jaccard index on top-10 and top-20 gene sets
     per centrality measure per database pair (from Step 5 output)

Database pairs for structural distance use undirected networks only
(Reactome, KEGG undirected, STRING ≥0.400, STRING ≥0.700 — four
networks → six pairs).  Centrality correlation and hub overlap include
KEGG directed as well (five networks → ten pairs).

Usage:
  python step6_cross_database_comparison.py \\
      --step2-dir ./results/step2/hallmark_pi3k \\
      --step5-dir ./results/step5/hallmark_pi3k \\
      --universe-name hallmark_pi3k \\
      --universe-file ./step1_gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
      --outdir ./results/step6

  # all three universes:
  python step6_cross_database_comparison.py \\
      --step2-dir  ./results/step2/hallmark_pi3k \\
                   ./results/step2/kegg_hsa04151 \\
                   ./results/step2/hallmark_dna_repair \\
      --step5-dir  ./results/step5/hallmark_pi3k \\
                   ./results/step5/kegg_hsa04151 \\
                   ./results/step5/hallmark_dna_repair \\
      --universe-name hallmark_pi3k kegg_hsa04151 hallmark_dna_repair \\
      --universe-file ./step1_gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
                      ./step1_gene_universes/gene_universe_kegg_hsa04151.txt \\
                      ./step1_gene_universes/gene_universe_hallmark_dna_repair.txt \\
      --outdir ./results/step6

Requires: pip install networkx pandas numpy scipy netrd
"""

import argparse, json, logging, sys, warnings
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S")
log = logging.getLogger("step6")

# suppress netrd/numpy harmless warnings
warnings.filterwarnings("ignore", category=SyntaxWarning)
warnings.filterwarnings("ignore", message=".*invalid value.*")


# ── network catalogue ──────────────────────────────────────────────

# Structural distance: undirected networks only (DeltaCon / portrait
# divergence are defined for undirected graphs).
STRUCTURAL_NETWORKS = {
    "Reactome":          ("network_reactome.graphml",         False),
    "KEGG (undirected)": ("network_kegg_undirected.graphml",  False),
    "STRING ≥0.400":     ("network_string_400.graphml",       False),
    "STRING ≥0.700":     ("network_string_700.graphml",       False),
}

# Centrality comparisons include KEGG directed (five networks → ten pairs).
ALL_NETWORKS = {
    "Reactome":          ("network_reactome.graphml",         False),
    "KEGG (directed)":   ("network_kegg_directed.graphml",    True),
    "KEGG (undirected)": ("network_kegg_undirected.graphml",  False),
    "STRING ≥0.400":     ("network_string_400.graphml",       False),
    "STRING ≥0.700":     ("network_string_700.graphml",       False),
}

CENTRALITY_MEASURES = ["degree", "betweenness", "eigenvector", "pagerank"]


# ── loading helpers ────────────────────────────────────────────────

def load_universe(path: Path) -> set:
    genes = {g.strip() for g in path.read_text().splitlines() if g.strip()}
    log.info("Universe file: %d genes from %s", len(genes), path.name)
    return genes


def load_network(step2_dir: Path, filename: str, directed: bool,
                 universe: set | None) -> nx.Graph | nx.DiGraph | None:
    """Load a GraphML, enforce direction, inject missing universe genes."""
    path = step2_dir / filename
    if not path.exists():
        log.warning("Not found (skipped?): %s", path)
        return None

    G = nx.read_graphml(str(path))
    if directed and not G.is_directed():
        G = G.to_directed()
    elif not directed and G.is_directed():
        G = G.to_undirected()

    if universe:
        missing = universe - set(G.nodes())
        if missing:
            G.add_nodes_from(missing)
            log.info("  Added %d isolate nodes from universe file", len(missing))
    return G


# ── Part 1: Structural Distance ───────────────────────────────────

def compute_structural_distances(graphs: dict, universe_name: str) -> list:
    """
    Compute DeltaCon and portrait divergence for every pair of
    undirected networks.  Both metrics require graphs on the same
    node set — guaranteed because Step 2 injects all universe genes.

    Returns a list of dicts (one per pair).
    """
    # Deferred import — user may not have netrd installed
    try:
        import netrd
    except ImportError:
        log.error("netrd is not installed — run:  pip install netrd")
        log.error("Structural distance computation skipped.")
        return []

    labels = list(graphs.keys())
    rows = []

    for la, lb in combinations(labels, 2):
        Ga, Gb = graphs[la], graphs[lb]
        if Ga is None or Gb is None:
            log.warning("  Skipping pair %s — %s (missing graph)", la, lb)
            rows.append(dict(universe=universe_name, db_a=la, db_b=lb,
                             deltacon=np.nan, portrait_divergence=np.nan,
                             note="missing graph"))
            continue

        na = Ga.number_of_edges()
        nb = Gb.number_of_edges()
        both_empty = (na == 0 and nb == 0)
        one_empty = (na == 0 or nb == 0)

        # Identical empty graphs → distance 0
        if both_empty:
            rows.append(dict(universe=universe_name, db_a=la, db_b=lb,
                             deltacon=0.0, portrait_divergence=0.0,
                             note="both graphs have 0 edges"))
            log.info("  %s vs %s: both 0 edges → distance 0.0", la, lb)
            continue

        # DeltaCon
        dc_val = np.nan
        try:
            dc = netrd.distance.DeltaCon()
            dc_val = float(dc.dist(Ga, Gb))
        except Exception as e:
            log.warning("  DeltaCon failed for %s vs %s: %s", la, lb, e)

        # Portrait divergence
        pd_val = np.nan
        try:
            pdv = netrd.distance.PortraitDivergence()
            pd_val = float(pdv.dist(Ga, Gb))
        except Exception as e:
            log.warning("  Portrait divergence failed for %s vs %s: %s", la, lb, e)

        note = ""
        if one_empty:
            note = f"one graph has 0 edges ({la}: {na}, {lb}: {nb})"

        rows.append(dict(universe=universe_name, db_a=la, db_b=lb,
                         deltacon=dc_val, portrait_divergence=pd_val,
                         note=note))
        log.info("  %s vs %s: DeltaCon=%.4f  Portrait=%.4f",
                 la, lb, dc_val, pd_val)

    return rows


# ── Part 2: Centrality Rank Correlation ────────────────────────────

def load_centrality_rankings(step5_dir: Path, universe_name: str) -> pd.DataFrame:
    """
    Load centrality_rankings.csv from Step 5 and filter to the target
    universe.  Handles both column-naming conventions:
      - Step 5 actual output: gene_universe, network, scope, gene, measure, score, rank
      - Step 6 canonical:     universe, database, scope, gene, measure, score, rank
    """
    path = step5_dir / "centrality_rankings.csv"
    if not path.exists():
        log.error("Step 5 centrality file not found: %s", path)
        return pd.DataFrame()

    df = pd.read_csv(path)

    # Normalise column names from Step 5 → Step 6 convention
    rename_map = {}
    if "gene_universe" in df.columns and "universe" not in df.columns:
        rename_map["gene_universe"] = "universe"
    if "network" in df.columns and "database" not in df.columns:
        rename_map["network"] = "database"
    if rename_map:
        df = df.rename(columns=rename_map)
        log.info("  Renamed Step 5 columns: %s", rename_map)

    if "universe" not in df.columns:
        log.error("centrality_rankings.csv has no 'universe' or "
                  "'gene_universe' column — cannot filter")
        return pd.DataFrame()

    return df[df["universe"] == universe_name].copy()


def compute_rank_correlations(cent_df: pd.DataFrame,
                              universe_name: str,
                              scope: str = "lcc") -> list:
    """
    For each centrality measure and each database pair, compute
    Spearman ρ and Kendall τ-b on the per-gene ranks.

    Uses the specified scope (default 'lcc', also available 'full_graph').
    When a database × measure has fewer than 3 genes (e.g. Reactome
    LCC too small), that pair is skipped.
    """
    rows = []
    df = cent_df[cent_df["scope"] == scope]

    if df.empty:
        log.warning("  No centrality data for scope '%s' — skipping "
                    "rank correlation", scope)
        return rows

    databases = sorted(df["database"].unique())

    for measure in CENTRALITY_MEASURES:
        mdf = df[df["measure"] == measure]

        for da, db in combinations(databases, 2):
            rk_a = mdf.loc[mdf["database"] == da, ["gene", "rank"]].set_index("gene")
            rk_b = mdf.loc[mdf["database"] == db, ["gene", "rank"]].set_index("gene")

            # Intersect to genes present in both scopes
            shared = rk_a.index.intersection(rk_b.index)

            if len(shared) < 3:
                rows.append(dict(
                    universe=universe_name, scope=scope,
                    measure=measure, db_a=da, db_b=db,
                    n_genes=len(shared),
                    spearman_rho=np.nan, spearman_p=np.nan,
                    kendall_tau=np.nan, kendall_p=np.nan,
                    note="fewer than 3 shared genes in scope"))
                continue

            va = rk_a.loc[shared, "rank"].values.astype(float)
            vb = rk_b.loc[shared, "rank"].values.astype(float)

            sp_rho, sp_p = stats.spearmanr(va, vb)
            kt_tau, kt_p = stats.kendalltau(va, vb)

            rows.append(dict(
                universe=universe_name, scope=scope,
                measure=measure, db_a=da, db_b=db,
                n_genes=int(len(shared)),
                spearman_rho=round(float(sp_rho), 6),
                spearman_p=float(sp_p),
                kendall_tau=round(float(kt_tau), 6),
                kendall_p=float(kt_p),
                note=""))

    return rows


# ── Part 3: Hub-Set Overlap (Jaccard) ─────────────────────────────

def load_hub_gene_lists(step5_dir: Path, universe_name: str) -> pd.DataFrame:
    """
    Load hub_gene_lists.csv from Step 5.  Handles both formats:

      Step 5 actual: gene_universe, network, scope, measure, K, top_genes, n_genes
        → top_genes is semicolon-separated; one row per (db, measure, K)
      Step 6 expected: universe, database, scope, measure, k, gene
        → one row per gene

    This function normalises to the Step 6 convention (one row per gene).
    """
    path = step5_dir / "hub_gene_lists.csv"
    if not path.exists():
        log.error("Step 5 hub gene file not found: %s", path)
        return pd.DataFrame()

    df = pd.read_csv(path)

    # Normalise column names
    rename_map = {}
    if "gene_universe" in df.columns and "universe" not in df.columns:
        rename_map["gene_universe"] = "universe"
    if "network" in df.columns and "database" not in df.columns:
        rename_map["network"] = "database"
    if "K" in df.columns and "k" not in df.columns:
        rename_map["K"] = "k"
    if rename_map:
        df = df.rename(columns=rename_map)
        log.info("  Renamed Step 5 hub columns: %s", rename_map)

    if "universe" not in df.columns:
        log.error("hub_gene_lists.csv has no 'universe' or "
                  "'gene_universe' column — cannot filter")
        return pd.DataFrame()

    df = df[df["universe"] == universe_name].copy()

    # Explode semicolon-separated top_genes → one row per gene
    if "top_genes" in df.columns and "gene" not in df.columns:
        log.info("  Exploding top_genes → one row per gene")
        df["gene"] = df["top_genes"].str.split(";")
        df = df.explode("gene", ignore_index=True)
        df = df.drop(columns=["top_genes", "n_genes"], errors="ignore")

    return df


def jaccard(set_a: set, set_b: set) -> float:
    """Jaccard index — |A ∩ B| / |A ∪ B|.  Returns 0.0 if both empty."""
    if not set_a and not set_b:
        return 0.0
    return len(set_a & set_b) / len(set_a | set_b)


def compute_hub_overlap(hub_df: pd.DataFrame,
                        universe_name: str,
                        scope: str = "lcc") -> list:
    """
    For each centrality measure, each K ∈ {10, 20}, and each database
    pair, compute the Jaccard index of the top-K gene sets.
    """
    rows = []
    df = hub_df[hub_df["scope"] == scope]

    if df.empty:
        log.warning("  No hub data for scope '%s' — skipping hub overlap",
                    scope)
        return rows

    databases = sorted(df["database"].unique())

    for measure in CENTRALITY_MEASURES:
        for k in [10, 20]:
            mdf = df[(df["measure"] == measure) & (df["k"] == k)]

            for da, db in combinations(databases, 2):
                genes_a = set(mdf.loc[mdf["database"] == da, "gene"])
                genes_b = set(mdf.loc[mdf["database"] == db, "gene"])

                jac = jaccard(genes_a, genes_b)
                n_intersect = len(genes_a & genes_b)
                n_union = len(genes_a | genes_b)

                note = ""
                if not genes_a and not genes_b:
                    note = "both hub sets empty"
                elif not genes_a or not genes_b:
                    empty_db = da if not genes_a else db
                    note = f"{empty_db} hub set empty"

                rows.append(dict(
                    universe=universe_name, scope=scope,
                    measure=measure, k=k,
                    db_a=da, db_b=db,
                    jaccard=round(jac, 6),
                    n_intersection=n_intersect,
                    n_union=n_union,
                    size_a=len(genes_a),
                    size_b=len(genes_b),
                    note=note))

    return rows


# ── Diagnostic: top discordant genes ───────────────────────────────

def find_discordant_genes(cent_df: pd.DataFrame,
                          universe_name: str,
                          scope: str = "lcc",
                          top_n: int = 10) -> list:
    """
    For each centrality measure and database pair, find the genes
    with the largest absolute rank difference.  This feeds the
    biological case study analysis in later steps.
    """
    rows = []
    df = cent_df[cent_df["scope"] == scope]

    if df.empty:
        return rows

    databases = sorted(df["database"].unique())

    for measure in CENTRALITY_MEASURES:
        mdf = df[df["measure"] == measure]

        for da, db in combinations(databases, 2):
            rk_a = mdf.loc[mdf["database"] == da, ["gene", "rank"]].set_index("gene")
            rk_b = mdf.loc[mdf["database"] == db, ["gene", "rank"]].set_index("gene")

            shared = rk_a.index.intersection(rk_b.index)
            if len(shared) < 3:
                continue

            diff = (rk_a.loc[shared, "rank"] - rk_b.loc[shared, "rank"]).abs()
            diff = diff.sort_values(ascending=False)

            for gene in diff.head(top_n).index:
                rows.append(dict(
                    universe=universe_name, scope=scope,
                    measure=measure, db_a=da, db_b=db,
                    gene=gene,
                    rank_in_a=int(rk_a.loc[gene, "rank"]),
                    rank_in_b=int(rk_b.loc[gene, "rank"]),
                    abs_rank_diff=int(diff.loc[gene])))

    return rows


# ── Summary builder ────────────────────────────────────────────────

def build_summary(struct_rows, corr_rows, hub_rows, discord_rows,
                  universe_name: str) -> dict:
    """Concise JSON summary for the pipeline log."""
    summary: dict = {"universe": universe_name}

    # Structural distance highlights
    if struct_rows:
        sdf = pd.DataFrame(struct_rows)
        valid = sdf.dropna(subset=["deltacon"])
        if not valid.empty:
            summary["structural_distance"] = {
                "n_pairs": len(valid),
                "deltacon_range": [round(float(valid["deltacon"].min()), 4),
                                   round(float(valid["deltacon"].max()), 4)],
                "portrait_div_range": [round(float(valid["portrait_divergence"].min()), 4),
                                       round(float(valid["portrait_divergence"].max()), 4)],
            }

    # Rank correlation highlights
    if corr_rows:
        cdf = pd.DataFrame(corr_rows)
        valid = cdf.dropna(subset=["spearman_rho"])
        if not valid.empty:
            summary["rank_correlation"] = {
                "n_valid_pairs": len(valid),
                "spearman_rho_range": [round(float(valid["spearman_rho"].min()), 4),
                                        round(float(valid["spearman_rho"].max()), 4)],
                "median_spearman_rho": round(float(valid["spearman_rho"].median()), 4),
                "kendall_tau_range": [round(float(valid["kendall_tau"].min()), 4),
                                      round(float(valid["kendall_tau"].max()), 4)],
            }

    # Hub overlap highlights
    if hub_rows:
        hdf = pd.DataFrame(hub_rows)
        valid = hdf[hdf["note"] == ""]
        if not valid.empty:
            for k in [10, 20]:
                kdf = valid[valid["k"] == k]
                if not kdf.empty:
                    summary[f"hub_overlap_k{k}"] = {
                        "n_pairs": len(kdf),
                        "jaccard_range": [round(float(kdf["jaccard"].min()), 4),
                                          round(float(kdf["jaccard"].max()), 4)],
                        "mean_jaccard": round(float(kdf["jaccard"].mean()), 4),
                    }

    # Top discordant gene example
    if discord_rows:
        ddf = pd.DataFrame(discord_rows)
        top = ddf.nlargest(1, "abs_rank_diff")
        if not top.empty:
            r = top.iloc[0]
            summary["most_discordant_gene"] = {
                "gene": r["gene"], "measure": r["measure"],
                "db_a": r["db_a"], "db_b": r["db_b"],
                "rank_a": int(r["rank_in_a"]), "rank_b": int(r["rank_in_b"]),
                "abs_diff": int(r["abs_rank_diff"]),
            }

    return summary


# ── Main: per-universe pipeline ────────────────────────────────────

def run_universe(step2_dir: Path, step5_dir: Path,
                 universe_name: str, universe_file: Path,
                 outdir: Path) -> dict:
    """Execute all three comparison approaches for one gene universe."""
    udir = outdir / universe_name
    udir.mkdir(parents=True, exist_ok=True)
    log.info("=" * 60)
    log.info("Universe: %s", universe_name)
    log.info("=" * 60)

    universe = load_universe(universe_file)

    # ── Load networks ──────────────────────────────────────────────
    log.info("Loading undirected networks for structural distance …")
    struct_graphs = {}
    for label, (fname, directed) in STRUCTURAL_NETWORKS.items():
        G = load_network(step2_dir, fname, directed=False, universe=universe)
        struct_graphs[label] = G
        if G:
            log.info("  %-20s  %d nodes, %d edges",
                     label, G.number_of_nodes(), G.number_of_edges())

    # ── Part 1: Structural distance ────────────────────────────────
    log.info("Computing structural distances (DeltaCon + portrait "
             "divergence) …")
    struct_rows = compute_structural_distances(struct_graphs, universe_name)

    # ── Load Step 5 data ───────────────────────────────────────────
    log.info("Loading Step 5 centrality rankings …")
    cent_df = load_centrality_rankings(step5_dir, universe_name)
    hub_df = load_hub_gene_lists(step5_dir, universe_name)

    if cent_df.empty:
        log.error("No centrality data for %s — rank correlation and "
                  "hub overlap skipped", universe_name)
        corr_rows, hub_rows, discord_rows = [], [], []
    else:
        # Detect scope name: Step 5 may use "lcc_only" instead of "lcc"
        available_scopes = set(cent_df["scope"].unique())
        lcc_scope = "lcc_only" if "lcc_only" in available_scopes else "lcc"
        log.info("  Using scope '%s' (available: %s)", lcc_scope, available_scopes)

        # ── Part 2: Rank correlation ───────────────────────────────
        log.info("Computing centrality rank correlations (%s scope) …", lcc_scope)
        corr_rows = compute_rank_correlations(cent_df, universe_name, scope=lcc_scope)

        # ── Part 3: Hub overlap ────────────────────────────────────
        log.info("Computing hub-set overlap (Jaccard, %s scope) …", lcc_scope)
        hub_rows = compute_hub_overlap(hub_df, universe_name, scope=lcc_scope)

        # ── Bonus: discordant genes for case study ─────────────────
        log.info("Identifying top rank-discordant genes …")
        discord_rows = find_discordant_genes(cent_df, universe_name,
                                             scope=lcc_scope, top_n=10)

    # ── Write outputs ──────────────────────────────────────────────
    if struct_rows:
        pd.DataFrame(struct_rows).to_csv(
            udir / "structural_distance.csv", index=False)
        log.info("  → %s", udir / "structural_distance.csv")

    if corr_rows:
        pd.DataFrame(corr_rows).to_csv(
            udir / "rank_correlation.csv", index=False)
        log.info("  → %s", udir / "rank_correlation.csv")

    if hub_rows:
        pd.DataFrame(hub_rows).to_csv(
            udir / "hub_overlap_jaccard.csv", index=False)
        log.info("  → %s", udir / "hub_overlap_jaccard.csv")

    if discord_rows:
        pd.DataFrame(discord_rows).to_csv(
            udir / "rank_discordant_genes.csv", index=False)
        log.info("  → %s", udir / "rank_discordant_genes.csv")

    # ── Summary ────────────────────────────────────────────────────
    summary = build_summary(struct_rows, corr_rows, hub_rows,
                            discord_rows, universe_name)
    return summary


# ── CLI entry point ────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Step 6 · Cross-Database Comparison Framework")

    ap.add_argument("--step2-dir", nargs="+", required=True,
                    help="Path(s) to Step 2 output directory for each universe")
    ap.add_argument("--step5-dir", nargs="+", required=True,
                    help="Path(s) to Step 5 output directory for each universe")
    ap.add_argument("--universe-name", nargs="+", required=True,
                    help="Short universe label(s) matching Step 2/5 convention")
    ap.add_argument("--universe-file", nargs="+", required=True,
                    help="Gene-list .txt file(s) from Step 1")
    ap.add_argument("--outdir", type=str, default="./results/step6",
                    help="Root output directory (default: ./results/step6)")

    args = ap.parse_args()

    n = len(args.universe_name)
    if not (len(args.step2_dir) == len(args.step5_dir) ==
            len(args.universe_file) == n):
        ap.error("--step2-dir, --step5-dir, --universe-name, and "
                 "--universe-file must have the same number of values")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    all_struct, all_corr, all_hub, all_discord = [], [], [], []
    summaries = []

    for i in range(n):
        s2 = Path(args.step2_dir[i])
        s5 = Path(args.step5_dir[i])
        name = args.universe_name[i]
        uf = Path(args.universe_file[i])

        summary = run_universe(s2, s5, name, uf, outdir)
        summaries.append(summary)

        # Collect per-universe CSVs for the combined file
        udir = outdir / name
        for fname, collector in [
            ("structural_distance.csv", all_struct),
            ("rank_correlation.csv", all_corr),
            ("hub_overlap_jaccard.csv", all_hub),
            ("rank_discordant_genes.csv", all_discord),
        ]:
            path = udir / fname
            if path.exists():
                collector.append(pd.read_csv(path))

    # ── Combined outputs across all universes ──────────────────────
    if all_struct:
        pd.concat(all_struct, ignore_index=True).to_csv(
            outdir / "structural_distance.csv", index=False)
    if all_corr:
        pd.concat(all_corr, ignore_index=True).to_csv(
            outdir / "rank_correlation.csv", index=False)
    if all_hub:
        pd.concat(all_hub, ignore_index=True).to_csv(
            outdir / "hub_overlap_jaccard.csv", index=False)
    if all_discord:
        pd.concat(all_discord, ignore_index=True).to_csv(
            outdir / "rank_discordant_genes.csv", index=False)

    # ── Master summary ─────────────────────────────────────────────
    master = {
        "step": 6,
        "description": "Cross-Database Comparison Framework",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "universes_processed": n,
        "universe_summaries": summaries,
    }
    summary_path = outdir / "step6_summary.json"
    summary_path.write_text(json.dumps(master, indent=2))
    log.info("Master summary → %s", summary_path)

    log.info("Step 6 complete.")


if __name__ == "__main__":
    main()
