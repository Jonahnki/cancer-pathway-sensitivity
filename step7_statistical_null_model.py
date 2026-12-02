#!/usr/bin/env python3
"""
Step 7 · Statistical Null Model
==================================
Cross-Resource Sensitivity Analysis Pipeline — Step 7 of 10

Generates permutation-based null distributions for every comparison
metric produced in Step 6, establishing whether observed cross-database
similarity or dissimilarity is statistically distinguishable from
chance-level structural correspondence.

Three permutation schemes (per the proposal):

  1. **Degree-preserving rewiring** (structural metrics):
     For each database pair, both undirected networks are independently
     rewired 1,000 times via NetworkX double_edge_swap (burn-in =
     10 × |E|).  DeltaCon and portrait divergence are recomputed on
     each pair of rewired networks.

  2. **Degree-preserving rewiring** (centrality rank correlations):
     Same rewiring scheme, but after rewiring, four centrality
     measures are recomputed on the LCC of each rewired graph,
     and Spearman ρ / Kendall τ-b are computed on the shared-gene
     intersection.  Covers all five databases (10 pairs).

  3. **Label-shuffling** (Jaccard hub overlap):
     Node labels are randomly shuffled 1,000 times per network
     (preserving graph structure, destroying gene identity).
     Equivalent to random K-subsets of each LCC — implemented
     as direct random sampling for efficiency.

Parallelised with multiprocessing.Pool for OVHcloud CPU execution.

Usage:
  python step7_statistical_null_model.py \\
      --step2-dir  ./results/step2/hallmark_pi3k \\
      --step6-dir  ./results/step6/hallmark_pi3k \\
      --universe-name hallmark_pi3k \\
      --universe-file ./step1_gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
      --outdir ./results/step7

  # all three universes (run sequentially within one invocation):
  python step7_statistical_null_model.py \\
      --step2-dir  ./results/step2/hallmark_pi3k \\
                   ./results/step2/kegg_hsa04151 \\
                   ./results/step2/hallmark_dna_repair \\
      --step6-dir  ./results/step6/hallmark_pi3k \\
                   ./results/step6/kegg_hsa04151 \\
                   ./results/step6/hallmark_dna_repair \\
      --universe-name hallmark_pi3k kegg_hsa04151 hallmark_dna_repair \\
      --universe-file ./step1_gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
                      ./step1_gene_universes/gene_universe_kegg_hsa04151.txt \\
                      ./step1_gene_universes/gene_universe_hallmark_dna_repair.txt \\
      --outdir ./results/step7

  # quick test (10 permutations, 2 workers):
  python step7_statistical_null_model.py \\
      --step2-dir  ./results/step2/hallmark_pi3k \\
      --step6-dir  ./results/step6/hallmark_pi3k \\
      --universe-name hallmark_pi3k \\
      --universe-file ./step1_gene_universes/gene_universe_hallmark_pi3k_akt_mtor.txt \\
      --outdir ./results/step7_test \\
      --n-permutations 10 --n-workers 2

Requires: pip install networkx pandas numpy scipy netrd
"""

import argparse, json, logging, os, sys, warnings
from datetime import datetime, timezone
from itertools import combinations
from multiprocessing import Pool
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S")
log = logging.getLogger("step7")

warnings.filterwarnings("ignore", category=SyntaxWarning)
warnings.filterwarnings("ignore", message=".*invalid value.*")

# minimum edges required for meaningful degree-preserving rewiring
MIN_EDGES_FOR_REWIRING = 4


# ── network catalogue ──────────────────────────────────────────────

STRUCTURAL_NETWORKS = {
    "Reactome":          ("network_reactome.graphml",         False),
    "KEGG (undirected)": ("network_kegg_undirected.graphml",  False),
    "STRING ≥0.400":     ("network_string_400.graphml",       False),
    "STRING ≥0.700":     ("network_string_700.graphml",       False),
}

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
    return genes


def load_network(step2_dir: Path, filename: str, directed: bool,
                 universe: set | None) -> nx.Graph | nx.DiGraph | None:
    path = step2_dir / filename
    if not path.exists():
        log.warning("Not found: %s", path)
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
    return G


# ── rewiring ───────────────────────────────────────────────────────

def rewire_undirected(G: nx.Graph, rng: np.random.RandomState) -> bool:
    """
    Degree-preserving rewiring via double_edge_swap.
    Burn-in = 10 × |E| successful swaps.
    Returns True if rewiring succeeded.
    """
    m = G.number_of_edges()
    if m < MIN_EDGES_FOR_REWIRING:
        return False
    nswap = 10 * m
    try:
        nx.double_edge_swap(G, nswap=nswap, max_tries=nswap * 100,
                            seed=int(rng.randint(0, 2**31)))
    except nx.NetworkXAlgorithmError:
        return False
    return True


def rewire_directed(G: nx.DiGraph, rng: np.random.RandomState) -> bool:
    """
    Degree-preserving rewiring for directed graphs.
    Preserves in-degree and out-degree of every node.
    Burn-in = 10 × |E| successful swaps.
    """
    m = G.number_of_edges()
    if m < MIN_EDGES_FOR_REWIRING:
        return False

    nswap = 10 * m
    max_tries = nswap * 100
    edges = list(G.edges())
    n_edges = len(edges)
    n_swaps = 0

    for _ in range(max_tries):
        if n_swaps >= nswap:
            break
        idx1, idx2 = rng.choice(n_edges, 2, replace=False)
        u, v = edges[idx1]
        x, y = edges[idx2]

        if u == x or v == y or u == y or x == v:
            continue
        if G.has_edge(u, y) or G.has_edge(x, v):
            continue

        G.remove_edge(u, v)
        G.remove_edge(x, y)
        G.add_edge(u, y)
        G.add_edge(x, v)
        edges[idx1] = (u, y)
        edges[idx2] = (x, v)
        n_swaps += 1

    return n_swaps > 0


def rewire(G, rng):
    """Dispatch to directed or undirected rewiring."""
    if G.is_directed():
        return rewire_directed(G, rng)
    return rewire_undirected(G, rng)


def rebuild_graph(nodes, edges, directed):
    """Reconstruct a graph from node/edge lists."""
    G = nx.DiGraph() if directed else nx.Graph()
    G.add_nodes_from(nodes)
    G.add_edges_from(edges)
    return G


# ── centrality (compact, with fallbacks) ───────────────────────────

def get_lcc(G):
    if G.is_directed():
        comps = list(nx.weakly_connected_components(G))
    else:
        comps = list(nx.connected_components(G))
    if not comps:
        return G.subgraph([]).copy()
    return G.subgraph(max(comps, key=len)).copy()


def compute_centralities(G):
    """Compute all 4 centrality measures.  Returns dict[measure → dict[node → score]]."""
    result = {}

    # Degree
    result["degree"] = dict(nx.degree_centrality(G))

    # Betweenness
    result["betweenness"] = dict(nx.betweenness_centrality(G, normalized=True))

    # Eigenvector (undirected projection for comparability)
    H = G.to_undirected() if G.is_directed() else G
    try:
        result["eigenvector"] = dict(nx.eigenvector_centrality(H, max_iter=1000, tol=1e-06))
    except (nx.PowerIterationFailedConvergence, nx.NetworkXException):
        try:
            result["eigenvector"] = dict(nx.eigenvector_centrality_numpy(H))
        except Exception:
            result["eigenvector"] = {n: 0.0 for n in H.nodes()}

    # PageRank
    try:
        result["pagerank"] = dict(nx.pagerank(G, alpha=0.85, max_iter=200, tol=1e-06))
    except (nx.PowerIterationFailedConvergence, nx.NetworkXException):
        try:
            result["pagerank"] = dict(nx.pagerank_numpy(G, alpha=0.85))
        except Exception:
            result["pagerank"] = {n: 0.0 for n in G.nodes()}

    return result


# ── multiprocessing context ────────────────────────────────────────

_WORKER_CTX: dict = {}


def _init_worker(ctx: dict):
    global _WORKER_CTX
    _WORKER_CTX = ctx


# ── Part 1: Structural Null ───────────────────────────────────────

def _structural_perm_worker(args):
    """
    Single permutation for structural distance null.
    Rewires both networks, computes DeltaCon + portrait divergence.
    """
    pair_key, seed = args
    pdata = _WORKER_CTX["pairs"][pair_key]
    rng = np.random.RandomState(seed)

    import netrd

    Ga = rebuild_graph(pdata["nodes"], pdata["edges_a"], directed=False)
    Gb = rebuild_graph(pdata["nodes"], pdata["edges_b"], directed=False)

    rewire_undirected(Ga, rng)
    rewire_undirected(Gb, rng)

    dc_val = np.nan
    pd_val = np.nan

    try:
        dc = netrd.distance.DeltaCon()
        dc_val = float(dc.dist(Ga, Gb))
    except Exception:
        pass

    try:
        pdv = netrd.distance.PortraitDivergence()
        pd_val = float(pdv.dist(Ga, Gb))
    except Exception:
        pass

    return (pair_key, seed, dc_val, pd_val)


def run_structural_null(graphs: dict, n_perms: int, n_workers: int,
                        universe_name: str) -> pd.DataFrame:
    """Run structural permutation null for all undirected pairs."""
    labels = list(graphs.keys())
    pairs_data = {}
    skipped = []

    for la, lb in combinations(labels, 2):
        Ga, Gb = graphs[la], graphs[lb]
        if Ga is None or Gb is None:
            skipped.append((la, lb, "missing graph"))
            continue
        ea, eb = Ga.number_of_edges(), Gb.number_of_edges()
        if ea < MIN_EDGES_FOR_REWIRING and eb < MIN_EDGES_FOR_REWIRING:
            skipped.append((la, lb, "both graphs have < %d edges" % MIN_EDGES_FOR_REWIRING))
            continue

        pk = f"{la}||{lb}"
        pairs_data[pk] = {
            "nodes": sorted(Ga.nodes()),
            "edges_a": list(Ga.edges()),
            "edges_b": list(Gb.edges()),
        }

    if skipped:
        for la, lb, reason in skipped:
            log.info("  Structural null skipped: %s vs %s — %s", la, lb, reason)

    if not pairs_data:
        log.warning("  No valid pairs for structural null")
        return pd.DataFrame()

    tasks = [(pk, seed) for pk in pairs_data for seed in range(n_perms)]
    log.info("  Dispatching %d structural permutations across %d workers …",
             len(tasks), n_workers)

    ctx = {"pairs": pairs_data}
    rows = []

    with Pool(n_workers, initializer=_init_worker, initargs=(ctx,)) as pool:
        done = 0
        for result in pool.imap_unordered(_structural_perm_worker, tasks,
                                          chunksize=max(1, n_perms // 10)):
            rows.append(result)
            done += 1
            if done % (len(tasks) // 5 + 1) == 0:
                log.info("    structural: %d / %d (%.0f%%)",
                         done, len(tasks), 100 * done / len(tasks))

    df = pd.DataFrame(rows, columns=["pair_key", "perm_idx",
                                      "deltacon", "portrait_divergence"])
    df[["db_a", "db_b"]] = df["pair_key"].str.split(r"\|\|", expand=True)
    df["universe"] = universe_name
    df = df.drop(columns=["pair_key"])
    return df


# ── Part 2: Centrality Rank Correlation Null ──────────────────────

def _centrality_perm_worker(args):
    """
    Single permutation for centrality rank correlation null.
    Rewires both networks, computes centrality on LCC, computes
    Spearman + Kendall on shared-gene intersection.
    """
    pair_key, seed = args
    pdata = _WORKER_CTX["pairs"][pair_key]
    rng = np.random.RandomState(seed)

    Ga = rebuild_graph(pdata["nodes"], pdata["edges_a"], pdata["dir_a"])
    Gb = rebuild_graph(pdata["nodes"], pdata["edges_b"], pdata["dir_b"])

    rewire(Ga, rng)
    rewire(Gb, rng)

    lcc_a = get_lcc(Ga)
    lcc_b = get_lcc(Gb)

    if lcc_a.number_of_nodes() < 3 or lcc_b.number_of_nodes() < 3:
        return (pair_key, seed, {m: (np.nan, np.nan)
                                 for m in CENTRALITY_MEASURES})

    cent_a = compute_centralities(lcc_a)
    cent_b = compute_centralities(lcc_b)

    shared = sorted(set(lcc_a.nodes()) & set(lcc_b.nodes()))
    if len(shared) < 3:
        return (pair_key, seed, {m: (np.nan, np.nan)
                                 for m in CENTRALITY_MEASURES})

    result = {}
    for m in CENTRALITY_MEASURES:
        va = np.array([cent_a[m].get(n, 0.0) for n in shared])
        vb = np.array([cent_b[m].get(n, 0.0) for n in shared])
        try:
            rho, _ = stats.spearmanr(va, vb)
        except Exception:
            rho = np.nan
        try:
            tau, _ = stats.kendalltau(va, vb)
        except Exception:
            tau = np.nan
        result[m] = (float(rho), float(tau))

    return (pair_key, seed, result)


def run_centrality_null(graphs: dict, n_perms: int, n_workers: int,
                        universe_name: str) -> pd.DataFrame:
    """Run centrality rank-correlation null for all network pairs."""
    labels = list(graphs.keys())
    pairs_data = {}
    skipped = []

    for la, lb in combinations(labels, 2):
        Ga, Gb = graphs[la], graphs[lb]
        if Ga is None or Gb is None:
            skipped.append((la, lb, "missing graph"))
            continue
        ea, eb = Ga.number_of_edges(), Gb.number_of_edges()
        if ea < MIN_EDGES_FOR_REWIRING and eb < MIN_EDGES_FOR_REWIRING:
            skipped.append((la, lb, "both graphs < %d edges" % MIN_EDGES_FOR_REWIRING))
            continue

        pk = f"{la}||{lb}"
        pairs_data[pk] = {
            "nodes": sorted(Ga.nodes()),
            "edges_a": list(Ga.edges()),
            "dir_a": Ga.is_directed(),
            "edges_b": list(Gb.edges()),
            "dir_b": Gb.is_directed(),
        }

    if skipped:
        for la, lb, reason in skipped:
            log.info("  Centrality null skipped: %s vs %s — %s", la, lb, reason)

    if not pairs_data:
        log.warning("  No valid pairs for centrality null")
        return pd.DataFrame()

    tasks = [(pk, seed) for pk in pairs_data for seed in range(n_perms)]
    log.info("  Dispatching %d centrality permutations across %d workers …",
             len(tasks), n_workers)

    ctx = {"pairs": pairs_data}
    rows = []

    with Pool(n_workers, initializer=_init_worker, initargs=(ctx,)) as pool:
        done = 0
        for result in pool.imap_unordered(_centrality_perm_worker, tasks,
                                          chunksize=max(1, n_perms // 10)):
            pair_key, seed, measures = result
            la, lb = pair_key.split("||")
            for m, (rho, tau) in measures.items():
                rows.append((universe_name, la, lb, m, seed, rho, tau))
            done += 1
            if done % (len(tasks) // 5 + 1) == 0:
                log.info("    centrality: %d / %d (%.0f%%)",
                         done, len(tasks), 100 * done / len(tasks))

    df = pd.DataFrame(rows, columns=["universe", "db_a", "db_b",
                                      "measure", "perm_idx",
                                      "spearman_rho", "kendall_tau"])
    return df


# ── Part 3: Jaccard Hub-Overlap Null (label shuffle) ──────────────

def run_jaccard_null(graphs: dict, n_perms: int,
                     universe_name: str) -> pd.DataFrame:
    """
    Label-shuffling null for Jaccard hub overlap.

    Per the proposal, node labels are randomly permuted within each
    network.  This is mathematically equivalent to drawing K random
    genes from each network's LCC, so we implement the efficient
    combinatorial version — no graph rewiring needed.
    """
    rows = []
    labels = list(graphs.keys())

    # Pre-compute LCC gene sets and original hub sets per database
    lcc_genes = {}
    for label, G in graphs.items():
        if G is None:
            lcc_genes[label] = set()
            continue
        lcc = get_lcc(G)
        lcc_genes[label] = set(lcc.nodes()) if lcc.number_of_nodes() >= 3 else set()

    rng = np.random.RandomState(42)

    for la, lb in combinations(labels, 2):
        genes_a = sorted(lcc_genes[la])
        genes_b = sorted(lcc_genes[lb])

        if not genes_a or not genes_b:
            log.info("  Jaccard null skipped: %s vs %s — empty LCC",
                     la, lb)
            continue

        for measure in CENTRALITY_MEASURES:
            for k in [10, 20]:
                ka = min(k, len(genes_a))
                kb = min(k, len(genes_b))

                for perm_idx in range(n_perms):
                    sample_a = set(rng.choice(genes_a, ka, replace=False))
                    sample_b = set(rng.choice(genes_b, kb, replace=False))

                    inter = len(sample_a & sample_b)
                    union = len(sample_a | sample_b)
                    jac = inter / union if union > 0 else 0.0

                    rows.append((universe_name, la, lb, measure, k,
                                 perm_idx, round(jac, 6)))

    df = pd.DataFrame(rows, columns=["universe", "db_a", "db_b",
                                      "measure", "k", "perm_idx",
                                      "jaccard"])
    return df


# ── P-value computation ───────────────────────────────────────────

def empirical_pvalue_two_tailed(observed: float,
                                null_values: np.ndarray) -> tuple:
    """
    Two-tailed empirical p-value.
    Returns (p_value, null_mean, null_std, n_valid).
    """
    valid = null_values[~np.isnan(null_values)]
    n = len(valid)

    if n == 0:
        return (np.nan, np.nan, np.nan, 0)

    null_mean = float(np.mean(valid))
    null_std = float(np.std(valid, ddof=1)) if n > 1 else 0.0

    # Two-tailed: fraction of null values as extreme or more extreme
    # than the observed value
    n_extreme = np.sum(np.abs(valid - null_mean) >=
                       np.abs(observed - null_mean))
    p_value = (n_extreme + 1) / (n + 1)  # Phipson & Smyth correction

    return (round(float(p_value), 6), round(null_mean, 6),
            round(null_std, 6), int(n))


# ── Load Step 6 observed values ───────────────────────────────────

def load_observed_structural(step6_dir: Path) -> pd.DataFrame:
    p = step6_dir / "structural_distance.csv"
    if not p.exists():
        log.warning("Step 6 structural_distance.csv not found in %s", step6_dir)
        return pd.DataFrame()
    return pd.read_csv(p)


def load_observed_rank_corr(step6_dir: Path) -> pd.DataFrame:
    p = step6_dir / "rank_correlation.csv"
    if not p.exists():
        log.warning("Step 6 rank_correlation.csv not found in %s", step6_dir)
        return pd.DataFrame()
    return pd.read_csv(p)


def load_observed_jaccard(step6_dir: Path) -> pd.DataFrame:
    p = step6_dir / "hub_overlap_jaccard.csv"
    if not p.exists():
        log.warning("Step 6 hub_overlap_jaccard.csv not found in %s", step6_dir)
        return pd.DataFrame()
    return pd.read_csv(p)


# ── Compute p-values by joining observed + null ───────────────────

def compute_pvalues_structural(obs_df: pd.DataFrame,
                               null_df: pd.DataFrame,
                               universe_name: str) -> list:
    rows = []
    if obs_df.empty or null_df.empty:
        return rows

    for _, obs in obs_df.iterrows():
        la, lb = obs["db_a"], obs["db_b"]
        mask = (null_df["db_a"] == la) & (null_df["db_b"] == lb)
        ndf = null_df[mask]

        for metric in ["deltacon", "portrait_divergence"]:
            observed = obs[metric]
            if pd.isna(observed):
                rows.append(dict(
                    universe=universe_name, comparison_type="structural",
                    db_a=la, db_b=lb, metric=metric,
                    measure="", k="",
                    observed=np.nan, null_mean=np.nan, null_std=np.nan,
                    p_value=np.nan, n_valid_perms=0,
                    note=obs.get("note", "")))
                continue

            null_vals = ndf[metric].values
            p, nm, ns, nv = empirical_pvalue_two_tailed(observed, null_vals)

            rows.append(dict(
                universe=universe_name, comparison_type="structural",
                db_a=la, db_b=lb, metric=metric,
                measure="", k="",
                observed=round(float(observed), 6),
                null_mean=nm, null_std=ns,
                p_value=p, n_valid_perms=nv,
                note=obs.get("note", "")))

    return rows


def compute_pvalues_centrality(obs_df: pd.DataFrame,
                               null_df: pd.DataFrame,
                               universe_name: str) -> list:
    rows = []
    if obs_df.empty or null_df.empty:
        return rows

    for _, obs in obs_df.iterrows():
        la, lb = obs["db_a"], obs["db_b"]
        measure = obs["measure"]
        mask = ((null_df["db_a"] == la) & (null_df["db_b"] == lb) &
                (null_df["measure"] == measure))
        ndf = null_df[mask]

        for metric, col in [("spearman_rho", "spearman_rho"),
                            ("kendall_tau", "kendall_tau")]:
            observed = obs[col]
            if pd.isna(observed):
                rows.append(dict(
                    universe=universe_name, comparison_type="centrality",
                    db_a=la, db_b=lb, metric=metric,
                    measure=measure, k="",
                    observed=np.nan, null_mean=np.nan, null_std=np.nan,
                    p_value=np.nan, n_valid_perms=0,
                    note=obs.get("note", "")))
                continue

            null_vals = ndf[col].values
            p, nm, ns, nv = empirical_pvalue_two_tailed(observed, null_vals)

            rows.append(dict(
                universe=universe_name, comparison_type="centrality",
                db_a=la, db_b=lb, metric=metric,
                measure=measure, k="",
                observed=round(float(observed), 6),
                null_mean=nm, null_std=ns,
                p_value=p, n_valid_perms=nv,
                note=obs.get("note", "")))

    return rows


def compute_pvalues_jaccard(obs_df: pd.DataFrame,
                            null_df: pd.DataFrame,
                            universe_name: str) -> list:
    rows = []
    if obs_df.empty or null_df.empty:
        return rows

    for _, obs in obs_df.iterrows():
        la, lb = obs["db_a"], obs["db_b"]
        measure = obs["measure"]
        k = obs["k"]
        mask = ((null_df["db_a"] == la) & (null_df["db_b"] == lb) &
                (null_df["measure"] == measure) & (null_df["k"] == k))
        ndf = null_df[mask]

        observed = obs["jaccard"]
        if pd.isna(observed):
            rows.append(dict(
                universe=universe_name, comparison_type="jaccard",
                db_a=la, db_b=lb, metric="jaccard",
                measure=measure, k=int(k),
                observed=np.nan, null_mean=np.nan, null_std=np.nan,
                p_value=np.nan, n_valid_perms=0,
                note=obs.get("note", "")))
            continue

        null_vals = ndf["jaccard"].values
        p, nm, ns, nv = empirical_pvalue_two_tailed(observed, null_vals)

        rows.append(dict(
            universe=universe_name, comparison_type="jaccard",
            db_a=la, db_b=lb, metric="jaccard",
            measure=measure, k=int(k),
            observed=round(float(observed), 6),
            null_mean=nm, null_std=ns,
            p_value=p, n_valid_perms=nv,
            note=obs.get("note", "")))

    return rows


# ── Summary builder ────────────────────────────────────────────────

def build_summary(pval_rows: list, universe_name: str,
                  n_perms: int) -> dict:
    summary = {
        "universe": universe_name,
        "n_permutations": n_perms,
    }

    if not pval_rows:
        return summary

    pdf = pd.DataFrame(pval_rows)
    valid = pdf.dropna(subset=["p_value"])

    if valid.empty:
        return summary

    # Count significant at alpha = 0.05
    sig = valid[valid["p_value"] < 0.05]
    summary["n_tests"] = len(valid)
    summary["n_significant_005"] = len(sig)
    summary["fraction_significant"] = round(len(sig) / len(valid), 4)

    # Breakdown by comparison type
    for ctype in ["structural", "centrality", "jaccard"]:
        sub = valid[valid["comparison_type"] == ctype]
        if sub.empty:
            continue
        s = sub[sub["p_value"] < 0.05]
        summary[f"{ctype}_tests"] = len(sub)
        summary[f"{ctype}_significant"] = len(s)

    # Most extreme observed-vs-null deviation
    if not valid.empty:
        valid_z = valid.copy()
        valid_z["z_score"] = np.where(
            valid_z["null_std"] > 0,
            (valid_z["observed"] - valid_z["null_mean"]) / valid_z["null_std"],
            np.nan)
        z_valid = valid_z.dropna(subset=["z_score"])
        if not z_valid.empty:
            most_extreme = z_valid.loc[z_valid["z_score"].abs().idxmax()]
            summary["most_extreme_deviation"] = {
                "comparison_type": most_extreme["comparison_type"],
                "metric": most_extreme["metric"],
                "db_a": most_extreme["db_a"],
                "db_b": most_extreme["db_b"],
                "z_score": round(float(most_extreme["z_score"]), 2),
                "p_value": float(most_extreme["p_value"]),
            }

    return summary


# ── Main: per-universe pipeline ────────────────────────────────────

def run_universe(step2_dir: Path, step6_dir: Path,
                 universe_name: str, universe_file: Path,
                 outdir: Path, n_perms: int, n_workers: int) -> dict:
    """Execute all three null models for one gene universe."""
    udir = outdir / universe_name
    udir.mkdir(parents=True, exist_ok=True)
    log.info("=" * 60)
    log.info("Universe: %s  (%d permutations, %d workers)",
             universe_name, n_perms, n_workers)
    log.info("=" * 60)

    universe = load_universe(universe_file)

    # ── Load networks ──────────────────────────────────────────────
    log.info("Loading undirected networks for structural null …")
    struct_graphs = {}
    for label, (fname, _) in STRUCTURAL_NETWORKS.items():
        G = load_network(step2_dir, fname, directed=False, universe=universe)
        struct_graphs[label] = G
        if G:
            log.info("  %-20s  %d nodes, %d edges",
                     label, G.number_of_nodes(), G.number_of_edges())

    log.info("Loading all networks for centrality null …")
    all_graphs = {}
    for label, (fname, directed) in ALL_NETWORKS.items():
        G = load_network(step2_dir, fname, directed=directed, universe=universe)
        all_graphs[label] = G
        if G:
            log.info("  %-20s  %d nodes, %d edges  (directed=%s)",
                     label, G.number_of_nodes(), G.number_of_edges(),
                     G.is_directed())

    # ── Load Step 6 observed values ────────────────────────────────
    log.info("Loading Step 6 observed values …")
    obs_struct = load_observed_structural(step6_dir)
    obs_corr = load_observed_rank_corr(step6_dir)
    obs_jac = load_observed_jaccard(step6_dir)

    # ── Part 1: Structural null ────────────────────────────────────
    log.info("Running structural null (DeltaCon + portrait divergence) …")
    null_struct_df = run_structural_null(struct_graphs, n_perms,
                                         n_workers, universe_name)
    if not null_struct_df.empty:
        null_struct_df.to_csv(udir / "null_dist_structural.csv", index=False)
        log.info("  → %s  (%d rows)", udir / "null_dist_structural.csv",
                 len(null_struct_df))

    # ── Part 2: Centrality null ────────────────────────────────────
    log.info("Running centrality rank-correlation null …")
    null_cent_df = run_centrality_null(all_graphs, n_perms,
                                       n_workers, universe_name)
    if not null_cent_df.empty:
        null_cent_df.to_csv(udir / "null_dist_centrality.csv", index=False)
        log.info("  → %s  (%d rows)", udir / "null_dist_centrality.csv",
                 len(null_cent_df))

    # ── Part 3: Jaccard null ───────────────────────────────────────
    log.info("Running Jaccard hub-overlap null (label shuffling) …")
    null_jac_df = run_jaccard_null(all_graphs, n_perms, universe_name)
    if not null_jac_df.empty:
        null_jac_df.to_csv(udir / "null_dist_jaccard.csv", index=False)
        log.info("  → %s  (%d rows)", udir / "null_dist_jaccard.csv",
                 len(null_jac_df))

    # ── Compute p-values ───────────────────────────────────────────
    log.info("Computing empirical p-values …")
    pval_rows = []
    pval_rows.extend(compute_pvalues_structural(obs_struct, null_struct_df,
                                                 universe_name))
    pval_rows.extend(compute_pvalues_centrality(obs_corr, null_cent_df,
                                                 universe_name))
    pval_rows.extend(compute_pvalues_jaccard(obs_jac, null_jac_df,
                                              universe_name))

    if pval_rows:
        pd.DataFrame(pval_rows).to_csv(udir / "null_pvalues.csv",
                                        index=False)
        log.info("  → %s  (%d tests)", udir / "null_pvalues.csv",
                 len(pval_rows))

    summary = build_summary(pval_rows, universe_name, n_perms)
    return summary


# ── CLI entry point ────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Step 7 · Statistical Null Model "
                    "(permutation-based, parallelised)")

    ap.add_argument("--step2-dir", nargs="+", required=True,
                    help="Path(s) to Step 2 output directory for each universe")
    ap.add_argument("--step6-dir", nargs="+", required=True,
                    help="Path(s) to Step 6 output directory for each universe")
    ap.add_argument("--universe-name", nargs="+", required=True,
                    help="Short universe label(s)")
    ap.add_argument("--universe-file", nargs="+", required=True,
                    help="Gene-list .txt file(s) from Step 1")
    ap.add_argument("--outdir", type=str, default="./results/step7",
                    help="Root output directory (default: ./results/step7)")

    ap.add_argument("--n-permutations", type=int, default=1000,
                    help="Number of permutations per pair (default: 1000)")
    ap.add_argument("--n-workers", type=int, default=0,
                    help="Number of parallel workers (default: cpu_count - 1)")

    args = ap.parse_args()

    n = len(args.universe_name)
    if not (len(args.step2_dir) == len(args.step6_dir) ==
            len(args.universe_file) == n):
        ap.error("--step2-dir, --step6-dir, --universe-name, and "
                 "--universe-file must have the same number of values")

    n_workers = args.n_workers
    if n_workers <= 0:
        n_workers = max(1, (os.cpu_count() or 2) - 1)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    all_pval_rows = []
    summaries = []

    for i in range(n):
        s2 = Path(args.step2_dir[i])
        s6 = Path(args.step6_dir[i])
        name = args.universe_name[i]
        uf = Path(args.universe_file[i])

        summary = run_universe(s2, s6, name, uf, outdir,
                               args.n_permutations, n_workers)
        summaries.append(summary)

        # Collect p-values for the combined file
        pv = outdir / name / "null_pvalues.csv"
        if pv.exists():
            all_pval_rows.append(pd.read_csv(pv))

    # ── Combined p-values across all universes ─────────────────────
    if all_pval_rows:
        pd.concat(all_pval_rows, ignore_index=True).to_csv(
            outdir / "null_pvalues.csv", index=False)
        log.info("Combined p-values → %s", outdir / "null_pvalues.csv")

    # ── Master summary ─────────────────────────────────────────────
    master = {
        "step": 7,
        "description": "Statistical Null Model (permutation-based)",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "n_permutations": args.n_permutations,
        "n_workers": n_workers,
        "universes_processed": n,
        "universe_summaries": summaries,
    }
    summary_path = outdir / "step7_summary.json"
    summary_path.write_text(json.dumps(master, indent=2))
    log.info("Master summary → %s", summary_path)

    log.info("Step 7 complete.")


if __name__ == "__main__":
    main()
