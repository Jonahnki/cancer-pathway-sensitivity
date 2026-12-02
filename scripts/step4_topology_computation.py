#!/usr/bin/env python3
"""
Step 4 · Topology Computation
==============================
Cross-Resource Sensitivity Analysis Pipeline — Step 4 of 10

For each database-derived network produced by Step 2, computes:
  1. Basic graph metrics: node count, edge count, density
  2. Isolate analysis: count and fraction of degree-zero nodes
  3. Component structure: number of connected components, LCC size
     and its fraction of total nodes
  4. Global clustering coefficient (transitivity)
  5. Mean shortest path length (on LCC only)
  6. Degree distribution fitting: power-law, exponential, and
     lognormal models via the `powerlaw` package, with model
     comparison (loglikelihood ratio test)

Loads GraphML files from Step 2 and optionally the gene-universe
.txt file to verify that all universe genes are present (adding any
missing genes as explicit isolates).

Usage:
  python step4_topology_computation.py \\
      --step2-dir ./results/step2/hallmark_pi3k \\
      --universe-name hallmark_pi3k \\
      --universe-file ./step1_gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
      --outdir ./results/step4

  # all three universes:
  python step4_topology_computation.py \\
      --step2-dir  ./results/step2/hallmark_pi3k \\
                   ./results/step2/kegg_hsa04151 \\
                   ./results/step2/hallmark_dna_repair \\
      --universe-name hallmark_pi3k kegg_hsa04151 hallmark_dna_repair \\
      --universe-file ./step1_gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
                      ./step1_gene_universes/gene_universe_kegg_hsa04151.txt \\
                      ./step1_gene_universes/gene_universe_hallmark_dna_repair.txt \\
      --outdir ./results/step4

Requires: pip install networkx pandas powerlaw numpy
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
log = logging.getLogger("step4")

# Suppress powerlaw's noisy runtime warnings
warnings.filterwarnings("ignore", module="powerlaw")

# ── network catalogue ───────────────────────────────────────────────

NETWORK_FILES = {
    # slug → (filename, is_directed)
    "Reactome":            ("network_reactome.graphml",         False),
    "KEGG (directed)":     ("network_kegg_directed.graphml",    True),
    "KEGG (undirected)":   ("network_kegg_undirected.graphml",  False),
    "STRING ≥0.400":       ("network_string_400.graphml",       False),
    "STRING ≥0.700":       ("network_string_700.graphml",       False),
}


# ── loading ─────────────────────────────────────────────────────────

def load_universe(path: Path) -> set:
    """Load gene-universe .txt (one gene per line)."""
    genes = {g.strip() for g in path.read_text().splitlines() if g.strip()}
    log.info("Universe file: %d genes from %s", len(genes), path.name)
    return genes


def load_network(step2_dir: Path, filename: str, directed: bool,
                 universe: set | None) -> nx.Graph | nx.DiGraph | None:
    """
    Load a GraphML file; optionally add missing universe genes as isolates.
    Returns None if the file does not exist (database was skipped in Step 2).
    """
    path = step2_dir / filename
    if not path.exists():
        log.warning("Not found (skipped?): %s", path)
        return None

    G = nx.read_graphml(str(path))

    # Enforce directed / undirected as expected
    if directed and not G.is_directed():
        G = G.to_directed()
    elif not directed and G.is_directed():
        G = G.to_undirected()

    # Inject missing universe genes as explicit isolates
    if universe:
        existing = set(G.nodes())
        missing = universe - existing
        if missing:
            G.add_nodes_from(missing)
            log.info("  Added %d isolate nodes from universe file", len(missing))

    return G


# ── basic metrics ───────────────────────────────────────────────────

def basic_metrics(G: nx.Graph | nx.DiGraph, label: str) -> dict:
    """Node count, edge count, density, isolates."""
    n = G.number_of_nodes()
    m = G.number_of_edges()
    density = nx.density(G)

    if G.is_directed():
        degrees = dict(G.degree())          # total degree for isolate detection
    else:
        degrees = dict(G.degree())

    isolates = [node for node, deg in degrees.items() if deg == 0]
    n_isolates = len(isolates)

    return {
        "network": label,
        "node_count": n,
        "edge_count": m,
        "density": round(density, 6),
        "isolate_count": n_isolates,
        "isolate_fraction": round(n_isolates / n, 4) if n else 0.0,
        "isolate_genes": sorted(isolates),
    }


# ── component structure ─────────────────────────────────────────────

def component_metrics(G: nx.Graph | nx.DiGraph) -> dict:
    """
    Connected-component analysis.  For directed graphs, uses the
    weakly-connected-component decomposition (the standard for
    reachability-based LCC in directed networks).
    """
    if G.is_directed():
        components = list(nx.weakly_connected_components(G))
    else:
        components = list(nx.connected_components(G))

    n = G.number_of_nodes()
    num_comp = len(components)
    lcc_nodes = max(components, key=len) if components else set()
    lcc_size = len(lcc_nodes)

    return {
        "num_components": num_comp,
        "lcc_size": lcc_size,
        "lcc_fraction": round(lcc_size / n, 4) if n else 0.0,
        "_lcc_nodes": lcc_nodes,  # private, used downstream
    }


# ── clustering ──────────────────────────────────────────────────────

def clustering_metric(G: nx.Graph | nx.DiGraph) -> float:
    """
    Global clustering coefficient (transitivity).
    For directed graphs, compute on the undirected projection so the
    value is comparable across databases.
    """
    H = G.to_undirected() if G.is_directed() else G
    return round(nx.transitivity(H), 6)


# ── shortest paths (LCC only) ──────────────────────────────────────

def mean_shortest_path(G: nx.Graph | nx.DiGraph, lcc_nodes: set) -> float | None:
    """
    Mean shortest path length on the LCC.
    Returns None if LCC has fewer than 2 nodes.
    """
    if len(lcc_nodes) < 2:
        return None

    H = G.subgraph(lcc_nodes).copy()
    # Use undirected projection for comparability; for directed graphs
    # the strongly-connected giant component can be much smaller and
    # would bias the comparison.
    if H.is_directed():
        H = H.to_undirected()

    try:
        return round(nx.average_shortest_path_length(H), 4)
    except nx.NetworkXError:
        # If still disconnected after subgraph extraction (shouldn't happen)
        return None


# ── degree-distribution fitting ─────────────────────────────────────

def fit_degree_distribution(G: nx.Graph | nx.DiGraph, label: str) -> dict:
    """
    Fit the degree sequence to power-law, exponential, and lognormal
    models using the `powerlaw` package (Alstott et al., 2014).

    Returns fit parameters and log-likelihood ratio comparisons.
    """
    if G.is_directed():
        degrees = [d for _, d in G.degree()]
    else:
        degrees = [d for _, d in G.degree()]

    # Filter out zero-degree (isolates) — powerlaw requires positive values
    deg_nonzero = [d for d in degrees if d > 0]

    if len(deg_nonzero) < 10:
        return {
            "network": label,
            "note": "fewer than 10 non-zero-degree nodes — distribution fitting skipped",
            "n_nonzero": len(deg_nonzero),
        }

    import powerlaw

    deg_arr = np.array(deg_nonzero, dtype=float)

    fit = powerlaw.Fit(deg_arr, discrete=True, verbose=False)

    result = {
        "network": label,
        "n_total": len(degrees),
        "n_nonzero": len(deg_nonzero),
        "degree_min": int(min(deg_nonzero)),
        "degree_max": int(max(deg_nonzero)),
        "degree_mean": round(float(np.mean(deg_nonzero)), 2),
        "degree_median": float(np.median(deg_nonzero)),
        # Power-law fit
        "powerlaw_alpha": round(float(fit.alpha), 4),
        "powerlaw_xmin": float(fit.xmin),
        "powerlaw_sigma": round(float(fit.sigma), 4),
    }

    # Lognormal parameters
    try:
        mu = fit.lognormal.parameter1
        sigma_ln = fit.lognormal.parameter2
        result["lognormal_mu"] = round(float(mu), 4)
        result["lognormal_sigma"] = round(float(sigma_ln), 4)
    except Exception:
        result["lognormal_mu"] = None
        result["lognormal_sigma"] = None

    # Exponential parameter
    try:
        lam = fit.exponential.parameter1
        result["exponential_lambda"] = round(float(lam), 4)
    except Exception:
        result["exponential_lambda"] = None

    # Model comparisons: power_law vs alternatives
    for alt in ["exponential", "lognormal"]:
        try:
            R, p = fit.distribution_compare("power_law", alt, normalized_ratio=True)
            result[f"plr_powerlaw_vs_{alt}_R"] = round(float(R), 4)
            result[f"plr_powerlaw_vs_{alt}_p"] = round(float(p), 4)
            # R > 0 means power-law is better fit; R < 0 means alternative is better
            if p < 0.05:
                winner = "power_law" if R > 0 else alt
                result[f"plr_powerlaw_vs_{alt}_winner"] = winner
            else:
                result[f"plr_powerlaw_vs_{alt}_winner"] = "inconclusive"
        except Exception:
            result[f"plr_powerlaw_vs_{alt}_R"] = None
            result[f"plr_powerlaw_vs_{alt}_p"] = None
            result[f"plr_powerlaw_vs_{alt}_winner"] = "error"

    # Also compare lognormal vs exponential
    try:
        R, p = fit.distribution_compare("lognormal", "exponential", normalized_ratio=True)
        result["plr_lognormal_vs_exponential_R"] = round(float(R), 4)
        result["plr_lognormal_vs_exponential_p"] = round(float(p), 4)
        if p < 0.05:
            winner = "lognormal" if R > 0 else "exponential"
            result["plr_lognormal_vs_exponential_winner"] = winner
        else:
            result["plr_lognormal_vs_exponential_winner"] = "inconclusive"
    except Exception:
        result["plr_lognormal_vs_exponential_R"] = None
        result["plr_lognormal_vs_exponential_p"] = None
        result["plr_lognormal_vs_exponential_winner"] = "error"

    return result


# ── degree sequence CSV ─────────────────────────────────────────────

def save_degree_sequence(G: nx.Graph | nx.DiGraph, label: str,
                          universe_name: str) -> pd.DataFrame:
    """Return a DataFrame of per-node degrees for this network."""
    if G.is_directed():
        rows = []
        for node in G.nodes():
            rows.append({
                "gene_universe": universe_name,
                "network": label,
                "gene": node,
                "degree_total": G.degree(node),
                "in_degree": G.in_degree(node),
                "out_degree": G.out_degree(node),
            })
    else:
        rows = [{
            "gene_universe": universe_name,
            "network": label,
            "gene": node,
            "degree_total": G.degree(node),
            "in_degree": None,
            "out_degree": None,
        } for node in G.nodes()]
    return pd.DataFrame(rows)


# ── orchestrator for one universe ───────────────────────────────────

def analyse_universe(step2_dir: Path, universe_name: str,
                     universe_file: Path | None) -> dict:
    """Run all topology analyses on one gene-universe's Step 2 output."""

    universe = load_universe(universe_file) if universe_file else None

    topo_rows = []       # one row per network for the summary table
    degdist_results = [] # degree-distribution fitting results
    degree_dfs = []      # per-node degree DataFrames

    for label, (filename, directed) in NETWORK_FILES.items():
        G = load_network(step2_dir, filename, directed, universe)
        if G is None:
            continue

        log.info("─── %s ───", label)

        # 1. basic metrics
        bm = basic_metrics(G, label)
        log.info("  Nodes: %d  Edges: %d  Density: %.4f  Isolates: %d (%.1f%%)",
                 bm["node_count"], bm["edge_count"], bm["density"],
                 bm["isolate_count"], bm["isolate_fraction"] * 100)

        # 2. component structure
        cm = component_metrics(G)
        log.info("  Components: %d  LCC: %d nodes (%.1f%%)",
                 cm["num_components"], cm["lcc_size"],
                 cm["lcc_fraction"] * 100)

        # 3. clustering
        clust = clustering_metric(G)
        log.info("  Global clustering (transitivity): %.4f", clust)

        # 4. mean shortest path (LCC)
        msp = mean_shortest_path(G, cm["_lcc_nodes"])
        if msp is not None:
            log.info("  Mean shortest path (LCC): %.4f", msp)
        else:
            log.info("  Mean shortest path: N/A (LCC < 2 nodes)")

        # 5. degree distribution fitting
        dd = fit_degree_distribution(G, label)
        degdist_results.append(dd)
        if "powerlaw_alpha" in dd:
            log.info("  Degree fit: α=%.2f (xmin=%.0f) | PL vs exp: %s | PL vs lognorm: %s",
                     dd["powerlaw_alpha"], dd["powerlaw_xmin"],
                     dd.get("plr_powerlaw_vs_exponential_winner", "?"),
                     dd.get("plr_powerlaw_vs_lognormal_winner", "?"))

        # 6. degree sequence
        degree_dfs.append(save_degree_sequence(G, label, universe_name))

        # Assemble summary row (exclude private fields and large lists)
        row = {
            "gene_universe": universe_name,
            "network": label,
            "node_count": bm["node_count"],
            "edge_count": bm["edge_count"],
            "density": bm["density"],
            "isolate_count": bm["isolate_count"],
            "isolate_fraction": bm["isolate_fraction"],
            "num_components": cm["num_components"],
            "lcc_size": cm["lcc_size"],
            "lcc_fraction": cm["lcc_fraction"],
            "global_clustering": clust,
            "mean_shortest_path_lcc": msp,
            "is_directed": directed,
        }

        # Merge degree-distribution scalars
        for k, v in dd.items():
            if k not in ("network", "note") and not isinstance(v, (list, dict)):
                row[k] = v

        topo_rows.append(row)

    return {
        "topology_summary": topo_rows,
        "degdist_results": degdist_results,
        "degree_sequence": pd.concat(degree_dfs, ignore_index=True) if degree_dfs else pd.DataFrame(),
    }


# ── main ────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description="Step 4: Topology Computation")
    ap.add_argument("--step2-dir", nargs="+", required=True,
                    help="One or more Step 2 output directories")
    ap.add_argument("--universe-name", nargs="+", required=True,
                    help="Matching slugs for each --step2-dir")
    ap.add_argument("--universe-file", nargs="*", default=[],
                    help="Gene-universe .txt files (optional; adds missing genes as isolates)")
    ap.add_argument("--outdir", default="./results/step4")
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

    all_topo = []
    all_degdist = []
    all_degrees = []

    for i, (step2_dir, uname) in enumerate(zip(args.step2_dir, args.universe_name)):
        log.info("═" * 60)
        log.info("UNIVERSE: %s  (%s)", uname, step2_dir)
        log.info("═" * 60)

        ufile = Path(args.universe_file[i]) if args.universe_file else None
        result = analyse_universe(Path(step2_dir), uname, ufile)

        all_topo.extend(result["topology_summary"])
        all_degdist.extend(result["degdist_results"])
        if not result["degree_sequence"].empty:
            all_degrees.append(result["degree_sequence"])

    # ── save outputs ──

    # Topology summary table
    df_topo = pd.DataFrame(all_topo)
    df_topo.to_csv(out / "topology_summary.csv", index=False)
    log.info("\nSaved topology_summary.csv (%d rows)", len(df_topo))

    # Print compact summary table
    display_cols = ["gene_universe", "network", "node_count", "edge_count",
                    "density", "isolate_count", "lcc_size", "lcc_fraction",
                    "global_clustering", "mean_shortest_path_lcc"]
    avail = [c for c in display_cols if c in df_topo.columns]
    log.info("\n%s", df_topo[avail].to_string(index=False))

    # Degree-distribution fitting results
    df_dd = pd.DataFrame(all_degdist)
    df_dd.to_csv(out / "degree_distribution_fits.csv", index=False)
    log.info("\nSaved degree_distribution_fits.csv")

    # Full degree sequence (per-gene, per-network)
    if all_degrees:
        df_deg = pd.concat(all_degrees, ignore_index=True)
        df_deg.to_csv(out / "degree_sequence.csv", index=False)
        log.info("Saved degree_sequence.csv (%d rows)", len(df_deg))

    # Summary JSON
    summary = {
        "step": "04_topology_computation",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "gene_universes": args.universe_name,
        "networks_analysed": list(NETWORK_FILES.keys()),
        "metrics_computed": [
            "node_count", "edge_count", "density",
            "isolate_count", "isolate_fraction",
            "num_components", "lcc_size", "lcc_fraction",
            "global_clustering (transitivity)",
            "mean_shortest_path_lcc",
            "degree_distribution: power-law / exponential / lognormal fits + LR comparisons",
        ],
        "notes": [
            "Isolate handling: universe genes with zero edges retained as degree-0 nodes",
            "Clustering: computed on undirected projection for directed graphs (comparability)",
            "Mean shortest path: LCC only; directed graphs use undirected projection",
            "Degree-distribution fitting: powerlaw package, discrete=True, xmin estimated",
            "KEGG analysed as both directed and undirected per proposal specification",
        ],
        "files": sorted(f.name for f in out.iterdir() if f.is_file()),
    }
    (out / "step4_summary.json").write_text(json.dumps(summary, indent=2))

    log.info("\n✓  Step 4 complete → %s", out.resolve())
    return 0


if __name__ == "__main__":
    sys.exit(main())
