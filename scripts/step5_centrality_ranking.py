#!/usr/bin/env python3
"""
Step 5 · Centrality Ranking
=============================
Cross-Resource Sensitivity Analysis Pipeline — Step 5 of 10

Computes four centrality measures for every node in every network
produced by Step 2:

  1. Degree centrality         — local connectivity
  2. Betweenness centrality    — bridging / bottleneck role
  3. Eigenvector centrality    — global influence (neighbour-weighted)
  4. PageRank                  — damped directed-graph-friendly variant

Each measure is computed TWICE per network:
  (a) Full graph  — isolates receive defined zero values
  (b) LCC only    — the primary result per the proposal

For directed KEGG, PageRank uses the directed graph (its native form).
For undirected networks (Reactome, STRING, KEGG undirected projection),
PageRank is computed on the symmetrised adjacency and reduces to a
degree-weighted eigenvector variant (documented, not hidden).

Eigenvector centrality on disconnected graphs returns zeros for all
non-LCC nodes — this is expected and documented, not a bug.

Usage:
  python step5_centrality_ranking.py \\
      --step2-dir ./results/step2/hallmark_pi3k \\
      --universe-name hallmark_pi3k \\
      --universe-file ./step1_gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
      --outdir ./results/step5

  # all three universes:
  python step5_centrality_ranking.py \\
      --step2-dir  ./results/step2/hallmark_pi3k \\
                   ./results/step2/kegg_hsa04151 \\
                   ./results/step2/hallmark_dna_repair \\
      --universe-name hallmark_pi3k kegg_hsa04151 hallmark_dna_repair \\
      --universe-file ./step1_gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
                      ./step1_gene_universes/gene_universe_kegg_hsa04151.txt \\
                      ./step1_gene_universes/gene_universe_hallmark_dna_repair.txt \\
      --outdir ./results/step5

Requires: pip install networkx pandas numpy
"""

import argparse, json, logging, sys, warnings
from datetime import datetime, timezone
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S")
log = logging.getLogger("step5")

# ── network catalogue (must match Step 4) ───────────────────────────

NETWORK_FILES = {
    "Reactome":            ("network_reactome.graphml",         False),
    "KEGG (directed)":     ("network_kegg_directed.graphml",    True),
    "KEGG (undirected)":   ("network_kegg_undirected.graphml",  False),
    "STRING ≥0.400":       ("network_string_400.graphml",       False),
    "STRING ≥0.700":       ("network_string_700.graphml",       False),
}

CENTRALITY_MEASURES = ["degree", "betweenness", "eigenvector", "pagerank"]


# ── loading ─────────────────────────────────────────────────────────

def load_universe(path: Path) -> set:
    genes = {g.strip() for g in path.read_text().splitlines() if g.strip()}
    log.info("Universe file: %d genes from %s", len(genes), path.name)
    return genes


def load_network(step2_dir: Path, filename: str, directed: bool,
                 universe: set | None) -> nx.Graph | nx.DiGraph | None:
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


# ── centrality computation ──────────────────────────────────────────

def compute_degree_centrality(G):
    """Degree centrality — works on directed and undirected."""
    return nx.degree_centrality(G)


def compute_betweenness_centrality(G):
    """Betweenness centrality — works on directed and undirected."""
    return nx.betweenness_centrality(G, normalized=True)


def compute_eigenvector_centrality(G):
    """
    Eigenvector centrality.  On disconnected graphs this returns
    zeros for all non-LCC nodes — expected behaviour documented
    in the proposal (reviewer comment 6).

    For directed graphs, uses the undirected projection so the
    value is comparable across databases.
    """
    H = G.to_undirected() if G.is_directed() else G

    try:
        return nx.eigenvector_centrality(H, max_iter=1000, tol=1e-06)
    except nx.PowerIterationFailedConvergence:
        # Fall back to numpy eigenvector solver
        log.warning("  Eigenvector centrality: power iteration did not "
                    "converge, falling back to numpy solver")
        try:
            return nx.eigenvector_centrality_numpy(H)
        except Exception as e:
            log.warning("  Eigenvector centrality failed: %s — returning zeros", e)
            return {n: 0.0 for n in H.nodes()}


def compute_pagerank(G):
    """
    PageRank.  For directed KEGG this uses the directed graph
    (native form); for undirected networks it reduces to a
    degree-weighted eigenvector variant.

    The damping factor (alpha=0.85) is the standard default.
    """
    try:
        return nx.pagerank(G, alpha=0.85, max_iter=200, tol=1e-06)
    except nx.PowerIterationFailedConvergence:
        log.warning("  PageRank: power iteration did not converge, "
                    "falling back to numpy solver")
        try:
            return nx.pagerank_numpy(G, alpha=0.85)
        except Exception as e:
            log.warning("  PageRank failed: %s — returning zeros", e)
            return {n: 0.0 for n in G.nodes()}


COMPUTE_FNS = {
    "degree":       compute_degree_centrality,
    "betweenness":  compute_betweenness_centrality,
    "eigenvector":  compute_eigenvector_centrality,
    "pagerank":     compute_pagerank,
}


# ── LCC extraction ──────────────────────────────────────────────────

def get_lcc(G):
    """Return the largest connected component subgraph."""
    if G.is_directed():
        components = list(nx.weakly_connected_components(G))
    else:
        components = list(nx.connected_components(G))

    if not components:
        return G.subgraph([]).copy()

    lcc_nodes = max(components, key=len)
    return G.subgraph(lcc_nodes).copy()


# ── ranking builder ─────────────────────────────────────────────────

def build_centrality_table(G, label: str, universe_name: str,
                           scope: str) -> pd.DataFrame:
    """
    Compute all four centrality measures on G and return a tidy DataFrame.

    scope: "full_graph" or "lcc_only"
    """
    rows = []
    rankings = {}

    for measure, fn in COMPUTE_FNS.items():
        scores = fn(G)
        rankings[measure] = scores

        # Rank: highest centrality = rank 1
        sorted_genes = sorted(scores.keys(), key=lambda g: scores[g], reverse=True)
        rank_map = {}
        for rank, gene in enumerate(sorted_genes, 1):
            rank_map[gene] = rank

        for gene in sorted(G.nodes()):
            rows.append({
                "gene_universe": universe_name,
                "network": label,
                "scope": scope,
                "gene": gene,
                "measure": measure,
                "score": scores.get(gene, 0.0),
                "rank": rank_map.get(gene, len(G)),
            })

    return pd.DataFrame(rows)


def build_hub_table(df: pd.DataFrame, k_values=(10, 20)) -> pd.DataFrame:
    """
    Extract top-K genes per centrality measure per network per scope.
    This feeds directly into Step 6's Jaccard hub-overlap computation.
    """
    rows = []
    for (uname, net, scope, measure), grp in df.groupby(
            ["gene_universe", "network", "scope", "measure"]):
        grp_sorted = grp.sort_values("rank")
        for k in k_values:
            top_genes = grp_sorted.head(k)["gene"].tolist()
            rows.append({
                "gene_universe": uname,
                "network": net,
                "scope": scope,
                "measure": measure,
                "K": k,
                "top_genes": ";".join(top_genes),
                "n_genes": len(top_genes),
            })
    return pd.DataFrame(rows)


# ── orchestrator for one universe ───────────────────────────────────

def analyse_universe(step2_dir: Path, universe_name: str,
                     universe_file: Path | None) -> dict:
    universe = load_universe(universe_file) if universe_file else None

    all_tables = []
    summary_rows = []

    for label, (filename, directed) in NETWORK_FILES.items():
        G = load_network(step2_dir, filename, directed, universe)
        if G is None:
            continue

        log.info("─── %s ───", label)
        n_nodes = G.number_of_nodes()
        n_edges = G.number_of_edges()
        log.info("  Nodes: %d  Edges: %d  Directed: %s", n_nodes, n_edges, directed)

        # (a) Full graph
        log.info("  Computing centralities (full graph)...")
        df_full = build_centrality_table(G, label, universe_name, "full_graph")
        all_tables.append(df_full)

        # Log top-5 per measure
        for measure in CENTRALITY_MEASURES:
            sub = df_full[df_full["measure"] == measure].sort_values("rank").head(5)
            genes = ", ".join(f"{r['gene']}({r['score']:.4f})" for _, r in sub.iterrows())
            log.info("    [full] %-12s top-5: %s", measure, genes)

        # (b) LCC only
        lcc = get_lcc(G)
        lcc_size = lcc.number_of_nodes()
        log.info("  LCC: %d / %d nodes (%.1f%%)",
                 lcc_size, n_nodes, 100 * lcc_size / n_nodes if n_nodes else 0)

        if lcc_size >= 2:
            log.info("  Computing centralities (LCC only)...")
            df_lcc = build_centrality_table(lcc, label, universe_name, "lcc_only")
            all_tables.append(df_lcc)

            for measure in CENTRALITY_MEASURES:
                sub = df_lcc[df_lcc["measure"] == measure].sort_values("rank").head(5)
                genes = ", ".join(f"{r['gene']}({r['score']:.4f})" for _, r in sub.iterrows())
                log.info("    [lcc]  %-12s top-5: %s", measure, genes)
        else:
            log.info("  LCC too small for centrality (%d nodes) — skipping LCC scope", lcc_size)

        # Summary row
        summary_rows.append({
            "gene_universe": universe_name,
            "network": label,
            "is_directed": directed,
            "node_count": n_nodes,
            "edge_count": n_edges,
            "lcc_size": lcc_size,
            "lcc_fraction": round(lcc_size / n_nodes, 4) if n_nodes else 0.0,
            "pagerank_note": (
                "directed graph (native)" if directed
                else "symmetrised adjacency (degree-weighted eigenvector variant)"
            ),
        })

    return {
        "centrality_tables": all_tables,
        "summary_rows": summary_rows,
    }


# ── main ────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description="Step 5: Centrality Ranking")
    ap.add_argument("--step2-dir", nargs="+", required=True,
                    help="One or more Step 2 output directories")
    ap.add_argument("--universe-name", nargs="+", required=True,
                    help="Matching slugs for each --step2-dir")
    ap.add_argument("--universe-file", nargs="*", default=[],
                    help="Gene-universe .txt files (optional; adds missing genes as isolates)")
    ap.add_argument("--outdir", default="./results/step5")
    args = ap.parse_args()

    if len(args.step2_dir) != len(args.universe_name):
        log.error("--step2-dir and --universe-name must have the same number of entries")
        return 1
    if args.universe_file and len(args.universe_file) != len(args.universe_name):
        log.error("--universe-file count must match --universe-name count (or omit entirely)")
        return 1

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    log.info("Output → %s", out.resolve())

    all_tables = []
    all_summaries = []

    for i, (step2_dir, uname) in enumerate(zip(args.step2_dir, args.universe_name)):
        log.info("═" * 60)
        log.info("UNIVERSE: %s  (%s)", uname, step2_dir)
        log.info("═" * 60)

        ufile = Path(args.universe_file[i]) if args.universe_file else None
        result = analyse_universe(Path(step2_dir), uname, ufile)

        all_tables.extend(result["centrality_tables"])
        all_summaries.extend(result["summary_rows"])

    # ── save outputs ──

    # 1. Full centrality rankings (long-form: gene × measure × scope × network)
    df_all = pd.concat(all_tables, ignore_index=True)
    df_all.to_csv(out / "centrality_rankings.csv", index=False)
    log.info("\nSaved centrality_rankings.csv (%d rows)", len(df_all))

    # 2. Wide-form pivot: one row per gene, columns = measure_network
    #    (LCC scope only — the primary result)
    df_lcc = df_all[df_all["scope"] == "lcc_only"].copy()
    if not df_lcc.empty:
        df_lcc["col"] = df_lcc["measure"] + "_" + df_lcc["network"]
        for val_col, suffix in [("score", "scores"), ("rank", "ranks")]:
            pivot = df_lcc.pivot_table(
                index=["gene_universe", "gene"],
                columns="col",
                values=val_col
            )
            pivot = pivot.reset_index()
            fname = f"centrality_wide_{suffix}_lcc.csv"
            pivot.to_csv(out / fname, index=False)
            log.info("Saved %s (%d genes)", fname, len(pivot))

    # 3. Hub tables (top-K gene lists for Step 6)
    df_hubs = build_hub_table(df_all, k_values=(10, 20))
    df_hubs.to_csv(out / "hub_gene_lists.csv", index=False)
    log.info("Saved hub_gene_lists.csv (%d rows)", len(df_hubs))

    # 4. Network summary
    df_summ = pd.DataFrame(all_summaries)
    df_summ.to_csv(out / "centrality_network_summary.csv", index=False)

    # 5. Summary JSON
    summary = {
        "step": "05_centrality_ranking",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "gene_universes": args.universe_name,
        "networks_analysed": list(NETWORK_FILES.keys()),
        "centrality_measures": CENTRALITY_MEASURES,
        "scopes": ["full_graph", "lcc_only"],
        "hub_K_values": [10, 20],
        "notes": [
            "Primary result: LCC-restricted rankings (scope='lcc_only')",
            "Full-graph rankings: sensitivity check capturing coverage-dependent effects",
            "Eigenvector centrality: on disconnected graphs, non-LCC nodes receive zeros",
            "PageRank on KEGG directed: uses directed graph (native); on undirected networks: symmetrised adjacency",
            "Rank 1 = highest centrality score",
            "hub_gene_lists.csv: pre-extracted top-K sets for Step 6 Jaccard overlap",
        ],
        "files": sorted(f.name for f in out.iterdir() if f.is_file()),
    }
    (out / "step5_summary.json").write_text(json.dumps(summary, indent=2))

    log.info("\n✓  Step 5 complete → %s", out.resolve())
    return 0


if __name__ == "__main__":
    sys.exit(main())
