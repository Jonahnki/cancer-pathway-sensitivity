#!/usr/bin/env python3
"""
Step 8 · Robustness & Sensitivity Analysis
=============================================
Cross-Resource Sensitivity Analysis Pipeline — Step 8 of 10

Validates that the cross-database structural and ranking differences
observed in Steps 6–7 are robust — not artifacts of gene-universe
definition, hub-threshold choice, or single-network fragility.

Four analyses:

  1. **Bootstrap gene-universe subsampling**
     For each universe, draw 200 bootstrap resamples of 80% of the
     genes.  Re-derive every Step 6 metric (DeltaCon, portrait divergence,
     rank correlation, Jaccard) on the subsampled gene set.  Report 95%
     bootstrap CIs for each metric — if the CI excludes the null-model
     mean (from Step 7), the finding is bootstrap-confirmed.

  2. **Leave-one-database-out (LODO) stability**
     For each gene universe, systematically drop one database's network
     from the comparison set.  Recompute all pairwise metrics among the
     remaining databases.  Compare the reduced-set results to the full
     five-database results.  A finding that reverses direction or becomes
     non-significant when any single database is removed is flagged as
     fragile (database-dependent).

  3. **Hub-threshold sensitivity sweep**
     Step 6 uses K = {10, 20} for hub-set Jaccard.  Sweep K across
     {5, 10, 15, 20, 25, 30} and check whether the direction and
     significance of Jaccard overlap changes.  A step-function or
     reversal signals threshold dependence.

  4. **Cross-universe concordance**
     For each metric + database pair, check whether the three gene
     universes agree on direction and significance.  Concordant results
     (same direction in ≥ 2 of 3 universes, with p < 0.05 in ≥ 2)
     are flagged as "replicated."  Discordant results are flagged for
     the case-study narrative.

Reads from:
  - Step 2 graphml networks (for subsampling + LODO re-computation)
  - Step 5 centrality CSVs (for rank-based analyses)
  - Step 6 observed metrics CSVs
  - Step 7 null p-values and distributions

Writes to:
  --outdir/
    <universe>/
      bootstrap_ci.csv          — 95% CIs from gene-universe subsampling
      lodo_stability.csv        — LODO per-database-dropped results
      hub_threshold_sweep.csv   — Jaccard across K = {5..30}
    cross_universe_concordance.csv  — concordance across universes
    robustness_summary.json         — master digest

Usage:
  python step8_robustness_sensitivity.py \\
      --step2-dir  ./results/step2/hallmark_pi3k \\
                   ./results/step2/kegg_hsa04151 \\
                   ./results/step2/hallmark_dna_repair \\
      --step5-dir  ./results/step5/hallmark_pi3k \\
                   ./results/step5/kegg_hsa04151 \\
                   ./results/step5/hallmark_dna_repair \\
      --step6-dir  ./results/step6/hallmark_pi3k \\
                   ./results/step6/kegg_hsa04151 \\
                   ./results/step6/hallmark_dna_repair \\
      --step7-dir  ./results/step7 \\
      --universe-name hallmark_pi3k kegg_hsa04151 hallmark_dna_repair \\
      --universe-file ./results/step1/gene_universe_hallmark_pi3k_akt_mtor.txt \\
                      ./results/step1/gene_universe_kegg_hsa04151.txt \\
                      ./results/step1/gene_universe_hallmark_dna_repair.txt \\
      --outdir ./results/step8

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

warnings.filterwarnings("ignore", category=RuntimeWarning)

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S")
log = logging.getLogger("step8")


# ── Constants ─────────────────────────────────────────────────────────

STRUCTURAL_NETWORKS = {
    "Reactome":       ("network_reactome.graphml",      False),
    "KEGG_undirected":("network_kegg_undirected.graphml",False),
    "STRING_400":     ("network_string_400.graphml",    False),
    "STRING_700":     ("network_string_700.graphml",    False),
}

ALL_NETWORKS = {
    "Reactome":       ("network_reactome.graphml",      False),
    "KEGG_directed":  ("network_kegg_directed.graphml", True),
    "KEGG_undirected":("network_kegg_undirected.graphml",False),
    "STRING_400":     ("network_string_400.graphml",    False),
    "STRING_700":     ("network_string_700.graphml",    False),
}

CENTRALITY_MEASURES = ["degree", "betweenness", "closeness", "eigenvector"]

HUB_K_SWEEP = [5, 10, 15, 20, 25, 30]

N_BOOTSTRAP = 200
SUBSAMPLE_FRAC = 0.80
RANDOM_SEED = 42


# ── Helpers ───────────────────────────────────────────────────────────

def load_universe(path: Path) -> set:
    """Load a gene-list .txt file (one gene per line)."""
    genes = set()
    with open(path) as f:
        for line in f:
            g = line.strip()
            if g:
                genes.add(g)
    return genes


def load_network(step2_dir: Path, fname: str,
                 directed: bool, universe: set) -> nx.Graph:
    """Load a graphml and restrict to universe genes."""
    p = step2_dir / fname
    if not p.exists():
        return None
    G = nx.read_graphml(str(p))
    if not directed and G.is_directed():
        G = G.to_undirected()
    keep = set(G.nodes()) & universe
    G = G.subgraph(keep).copy()
    if G.number_of_nodes() == 0:
        return None
    return G


def subgraph_for_genes(G: nx.Graph, genes: set) -> nx.Graph:
    """Restrict graph to a subset of genes."""
    if G is None:
        return None
    keep = set(G.nodes()) & genes
    if not keep:
        return None
    return G.subgraph(keep).copy()


def compute_lcc(G: nx.Graph) -> nx.Graph:
    """Return the largest connected component."""
    if G is None or G.number_of_nodes() == 0:
        return None
    if G.is_directed():
        comps = nx.weakly_connected_components(G)
    else:
        comps = nx.connected_components(G)
    largest = max(comps, key=len)
    return G.subgraph(largest).copy()


# ── Metric computation (reusable across analyses) ────────────────────

def safe_deltacon(G1, G2):
    """DeltaCon similarity via netrd, returned as distance = 1 - sim."""
    try:
        import netrd
        d = netrd.distance.DeltaCon()
        A1 = nx.to_numpy_array(G1, nodelist=sorted(G1.nodes()))
        A2 = nx.to_numpy_array(G2, nodelist=sorted(G2.nodes()))

        # Align on shared nodes
        shared = sorted(set(G1.nodes()) & set(G2.nodes()))
        if len(shared) < 3:
            return np.nan
        idx1 = [sorted(G1.nodes()).index(n) for n in shared]
        idx2 = [sorted(G2.nodes()).index(n) for n in shared]
        A1_s = A1[np.ix_(idx1, idx1)]
        A2_s = A2[np.ix_(idx2, idx2)]

        val = d.dist(A1_s, A2_s)
        return float(val)
    except Exception:
        return np.nan


def safe_portrait_divergence(G1, G2):
    """Portrait divergence via netrd."""
    try:
        import netrd
        d = netrd.distance.PortraitDivergence()
        val = d.dist(G1, G2)
        return float(val)
    except Exception:
        return np.nan


def compute_centralities(G: nx.Graph) -> dict:
    """Compute degree, betweenness, closeness, eigenvector on LCC."""
    lcc = compute_lcc(G)
    if lcc is None or lcc.number_of_nodes() < 3:
        return {}
    result = {}
    result["degree"] = dict(nx.degree_centrality(lcc))
    result["betweenness"] = dict(nx.betweenness_centrality(lcc))
    result["closeness"] = dict(nx.closeness_centrality(lcc))
    try:
        result["eigenvector"] = dict(
            nx.eigenvector_centrality(lcc, max_iter=500, tol=1e-5))
    except nx.PowerIterationFailedConvergence:
        result["eigenvector"] = {}
    return result


def rank_genes(centrality_dict: dict) -> pd.Series:
    """Rank genes by centrality value (1 = highest)."""
    s = pd.Series(centrality_dict)
    return s.rank(ascending=False, method="average")


def spearman_rho(ranks_a: pd.Series, ranks_b: pd.Series):
    """Spearman ρ on shared genes."""
    shared = ranks_a.index.intersection(ranks_b.index)
    if len(shared) < 3:
        return np.nan
    r, _ = stats.spearmanr(ranks_a[shared], ranks_b[shared])
    return float(r)


def kendall_tau(ranks_a: pd.Series, ranks_b: pd.Series):
    """Kendall τ-b on shared genes."""
    shared = ranks_a.index.intersection(ranks_b.index)
    if len(shared) < 3:
        return np.nan
    t, _ = stats.kendalltau(ranks_a[shared], ranks_b[shared])
    return float(t)


def jaccard_top_k(ranks_a: pd.Series, ranks_b: pd.Series, k: int):
    """Jaccard index on top-K genes."""
    shared = ranks_a.index.intersection(ranks_b.index)
    if len(shared) < k:
        return np.nan
    top_a = set(ranks_a[shared].nsmallest(k).index)
    top_b = set(ranks_b[shared].nsmallest(k).index)
    inter = len(top_a & top_b)
    union = len(top_a | top_b)
    return inter / union if union > 0 else np.nan


# ══════════════════════════════════════════════════════════════════════
# Analysis 1: Bootstrap Gene-Universe Subsampling
# ══════════════════════════════════════════════════════════════════════

def run_bootstrap_subsampling(graphs_struct: dict, graphs_all: dict,
                              universe: set, universe_name: str,
                              step7_dir: Path,
                              n_boot: int = N_BOOTSTRAP,
                              frac: float = SUBSAMPLE_FRAC,
                              seed: int = RANDOM_SEED) -> pd.DataFrame:
    """
    Draw n_boot subsamples of frac * |universe| genes.
    For each subsample, recompute structural metrics + rank correlations
    + Jaccard on the subsampled graphs.  Return a DataFrame of all
    bootstrap replicates with 2.5/97.5 percentile CIs appended.
    """
    rng = np.random.default_rng(seed)
    gene_list = sorted(universe)
    n_sub = max(3, int(len(gene_list) * frac))
    log.info("  Bootstrap: %d resamples × %d/%d genes", n_boot, n_sub, len(gene_list))

    # Load null means from Step 7 for comparison
    null_means = {}
    pv_path = step7_dir / universe_name / "null_pvalues.csv"
    if pv_path.exists():
        pv_df = pd.read_csv(pv_path)
        for _, r in pv_df.iterrows():
            key = (r.get("comparison_type",""), r.get("db_a",""),
                   r.get("db_b",""), r.get("metric",""),
                   r.get("measure",""), str(r.get("k","")))
            null_means[key] = r.get("null_mean", np.nan)

    boot_rows = []

    for b in range(n_boot):
        if (b + 1) % 50 == 0:
            log.info("    bootstrap %d/%d", b + 1, n_boot)

        sub_genes = set(rng.choice(gene_list, size=n_sub, replace=False))

        # Structural metrics on subsampled graphs
        sub_struct = {lab: subgraph_for_genes(G, sub_genes)
                      for lab, G in graphs_struct.items()}
        for (la, lb) in combinations(sorted(sub_struct.keys()), 2):
            Ga, Gb = sub_struct[la], sub_struct[lb]
            if Ga is None or Gb is None:
                continue
            dc = safe_deltacon(Ga, Gb)
            pd_val = safe_portrait_divergence(Ga, Gb)
            boot_rows.append(dict(
                universe=universe_name, boot_iter=b,
                comparison_type="structural", db_a=la, db_b=lb,
                metric="deltacon", measure="", k="",
                value=dc))
            boot_rows.append(dict(
                universe=universe_name, boot_iter=b,
                comparison_type="structural", db_a=la, db_b=lb,
                metric="portrait_divergence", measure="", k="",
                value=pd_val))

        # Centrality ranks on subsampled graphs
        sub_all = {lab: subgraph_for_genes(G, sub_genes)
                   for lab, G in graphs_all.items()}
        centralities = {}
        for lab, G in sub_all.items():
            if G is not None:
                centralities[lab] = compute_centralities(G)

        for measure in CENTRALITY_MEASURES:
            ranks = {}
            for lab in centralities:
                if measure in centralities[lab] and centralities[lab][measure]:
                    ranks[lab] = rank_genes(centralities[lab][measure])
            for (la, lb) in combinations(sorted(ranks.keys()), 2):
                sr = spearman_rho(ranks[la], ranks[lb])
                kt = kendall_tau(ranks[la], ranks[lb])
                boot_rows.append(dict(
                    universe=universe_name, boot_iter=b,
                    comparison_type="centrality", db_a=la, db_b=lb,
                    metric="spearman_rho", measure=measure, k="",
                    value=sr))
                boot_rows.append(dict(
                    universe=universe_name, boot_iter=b,
                    comparison_type="centrality", db_a=la, db_b=lb,
                    metric="kendall_tau", measure=measure, k="",
                    value=kt))

            # Jaccard at K=10, K=20 (baseline K values from Step 6)
            for k in [10, 20]:
                for (la, lb) in combinations(sorted(ranks.keys()), 2):
                    jac = jaccard_top_k(ranks[la], ranks[lb], k)
                    boot_rows.append(dict(
                        universe=universe_name, boot_iter=b,
                        comparison_type="jaccard", db_a=la, db_b=lb,
                        metric="jaccard", measure=measure, k=k,
                        value=jac))

    if not boot_rows:
        return pd.DataFrame()

    bdf = pd.DataFrame(boot_rows)

    # Compute CIs per (comparison_type, db_a, db_b, metric, measure, k)
    group_cols = ["universe", "comparison_type", "db_a", "db_b",
                  "metric", "measure", "k"]
    ci_rows = []
    for key, grp in bdf.groupby(group_cols):
        vals = grp["value"].dropna().values
        if len(vals) < 10:
            continue
        ci_lo = float(np.percentile(vals, 2.5))
        ci_hi = float(np.percentile(vals, 97.5))
        ci_median = float(np.median(vals))
        ci_mean = float(np.mean(vals))
        ci_std = float(np.std(vals, ddof=1))

        # Check if CI excludes null mean
        nm_key = (str(key[1]), str(key[2]), str(key[3]),
                  str(key[4]), str(key[5]), str(key[6]))
        nm = null_means.get(nm_key, np.nan)
        excludes_null = False
        if not np.isnan(nm):
            excludes_null = (ci_lo > nm) or (ci_hi < nm)

        ci_rows.append(dict(
            universe=key[0], comparison_type=key[1],
            db_a=key[2], db_b=key[3],
            metric=key[4], measure=key[5], k=key[6],
            boot_mean=round(ci_mean, 6),
            boot_median=round(ci_median, 6),
            boot_std=round(ci_std, 6),
            ci_2_5=round(ci_lo, 6),
            ci_97_5=round(ci_hi, 6),
            null_mean=round(float(nm), 6) if not np.isnan(nm) else np.nan,
            ci_excludes_null=excludes_null,
            n_valid_boots=len(vals)))

    return pd.DataFrame(ci_rows)


# ══════════════════════════════════════════════════════════════════════
# Analysis 2: Leave-One-Database-Out (LODO) Stability
# ══════════════════════════════════════════════════════════════════════

def run_lodo(graphs_struct: dict, graphs_all: dict,
             universe_name: str, step6_dir: Path) -> pd.DataFrame:
    """
    For each database, drop it, recompute all metrics on remaining
    databases, and compare to full-set observed values from Step 6.
    """
    log.info("  LODO: testing stability when each database is removed")

    # Load Step 6 observed values for reference
    obs_struct_path = step6_dir / "structural_distance.csv"
    obs_corr_path = step6_dir / "rank_correlation.csv"
    obs_jac_path = step6_dir / "hub_overlap_jaccard.csv"

    obs_struct = pd.read_csv(obs_struct_path) if obs_struct_path.exists() else pd.DataFrame()
    obs_corr = pd.read_csv(obs_corr_path) if obs_corr_path.exists() else pd.DataFrame()
    obs_jac = pd.read_csv(obs_jac_path) if obs_jac_path.exists() else pd.DataFrame()

    all_dbs_struct = sorted(graphs_struct.keys())
    all_dbs_all = sorted(graphs_all.keys())

    rows = []

    for dropped_db in all_dbs_all:
        log.info("    dropping: %s", dropped_db)

        # Structural metrics (undirected only)
        remaining_struct = {k: v for k, v in graphs_struct.items()
                           if k != dropped_db and v is not None}
        for (la, lb) in combinations(sorted(remaining_struct.keys()), 2):
            dc = safe_deltacon(remaining_struct[la], remaining_struct[lb])
            pd_val = safe_portrait_divergence(remaining_struct[la],
                                               remaining_struct[lb])

            # Look up full-set observed value
            full_dc = _lookup_observed(obs_struct, la, lb, "deltacon")
            full_pd = _lookup_observed(obs_struct, la, lb, "portrait_divergence")

            rows.append(dict(
                universe=universe_name, dropped_db=dropped_db,
                comparison_type="structural", db_a=la, db_b=lb,
                metric="deltacon",
                lodo_value=round(dc, 6) if not np.isnan(dc) else np.nan,
                full_set_value=full_dc,
                abs_change=abs(dc - full_dc) if not (np.isnan(dc) or np.isnan(full_dc)) else np.nan))
            rows.append(dict(
                universe=universe_name, dropped_db=dropped_db,
                comparison_type="structural", db_a=la, db_b=lb,
                metric="portrait_divergence",
                lodo_value=round(pd_val, 6) if not np.isnan(pd_val) else np.nan,
                full_set_value=full_pd,
                abs_change=abs(pd_val - full_pd) if not (np.isnan(pd_val) or np.isnan(full_pd)) else np.nan))

        # Centrality metrics (all networks)
        remaining_all = {k: v for k, v in graphs_all.items()
                        if k != dropped_db and v is not None}
        centralities = {}
        for lab, G in remaining_all.items():
            centralities[lab] = compute_centralities(G)

        for measure in CENTRALITY_MEASURES:
            ranks = {}
            for lab in centralities:
                if measure in centralities[lab] and centralities[lab][measure]:
                    ranks[lab] = rank_genes(centralities[lab][measure])

            for (la, lb) in combinations(sorted(ranks.keys()), 2):
                sr = spearman_rho(ranks[la], ranks[lb])
                kt = kendall_tau(ranks[la], ranks[lb])

                full_sr = _lookup_corr(obs_corr, la, lb, measure, "spearman_rho")
                full_kt = _lookup_corr(obs_corr, la, lb, measure, "kendall_tau")

                rows.append(dict(
                    universe=universe_name, dropped_db=dropped_db,
                    comparison_type="centrality", db_a=la, db_b=lb,
                    metric="spearman_rho", measure=measure,
                    lodo_value=round(sr, 6) if not np.isnan(sr) else np.nan,
                    full_set_value=full_sr,
                    abs_change=abs(sr - full_sr) if not (np.isnan(sr) or np.isnan(full_sr)) else np.nan))
                rows.append(dict(
                    universe=universe_name, dropped_db=dropped_db,
                    comparison_type="centrality", db_a=la, db_b=lb,
                    metric="kendall_tau", measure=measure,
                    lodo_value=round(kt, 6) if not np.isnan(kt) else np.nan,
                    full_set_value=full_kt,
                    abs_change=abs(kt - full_kt) if not (np.isnan(kt) or np.isnan(full_kt)) else np.nan))

                for k in [10, 20]:
                    jac = jaccard_top_k(ranks[la], ranks[lb], k)
                    full_jac = _lookup_jaccard(obs_jac, la, lb, measure, k)
                    rows.append(dict(
                        universe=universe_name, dropped_db=dropped_db,
                        comparison_type="jaccard", db_a=la, db_b=lb,
                        metric="jaccard", measure=measure, k=k,
                        lodo_value=round(jac, 6) if not np.isnan(jac) else np.nan,
                        full_set_value=full_jac,
                        abs_change=abs(jac - full_jac) if not (np.isnan(jac) or np.isnan(full_jac)) else np.nan))

    return pd.DataFrame(rows) if rows else pd.DataFrame()


def _lookup_observed(obs_df, la, lb, col):
    if obs_df.empty or col not in obs_df.columns:
        return np.nan
    mask = ((obs_df["db_a"] == la) & (obs_df["db_b"] == lb)) | \
           ((obs_df["db_a"] == lb) & (obs_df["db_b"] == la))
    sub = obs_df[mask]
    if sub.empty:
        return np.nan
    return float(sub.iloc[0][col])


def _lookup_corr(obs_df, la, lb, measure, metric):
    if obs_df.empty or metric not in obs_df.columns:
        return np.nan
    mask = (((obs_df["db_a"] == la) & (obs_df["db_b"] == lb)) |
            ((obs_df["db_a"] == lb) & (obs_df["db_b"] == la))) & \
           (obs_df["measure"] == measure)
    sub = obs_df[mask]
    if sub.empty:
        return np.nan
    return float(sub.iloc[0][metric])


def _lookup_jaccard(obs_df, la, lb, measure, k):
    if obs_df.empty or "jaccard" not in obs_df.columns:
        return np.nan
    mask = (((obs_df["db_a"] == la) & (obs_df["db_b"] == lb)) |
            ((obs_df["db_a"] == lb) & (obs_df["db_b"] == la))) & \
           (obs_df["measure"] == measure) & (obs_df["k"] == k)
    sub = obs_df[mask]
    if sub.empty:
        return np.nan
    return float(sub.iloc[0]["jaccard"])


# ══════════════════════════════════════════════════════════════════════
# Analysis 3: Hub-Threshold Sensitivity Sweep
# ══════════════════════════════════════════════════════════════════════

def run_hub_threshold_sweep(graphs_all: dict,
                            universe_name: str) -> pd.DataFrame:
    """
    Sweep K in {5, 10, 15, 20, 25, 30} for Jaccard hub overlap.
    """
    log.info("  Hub-threshold sweep: K = %s", HUB_K_SWEEP)

    centralities = {}
    for lab, G in graphs_all.items():
        if G is not None:
            centralities[lab] = compute_centralities(G)

    rows = []
    for measure in CENTRALITY_MEASURES:
        ranks = {}
        for lab in centralities:
            if measure in centralities[lab] and centralities[lab][measure]:
                ranks[lab] = rank_genes(centralities[lab][measure])

        for k in HUB_K_SWEEP:
            for (la, lb) in combinations(sorted(ranks.keys()), 2):
                jac = jaccard_top_k(ranks[la], ranks[lb], k)
                rows.append(dict(
                    universe=universe_name, measure=measure,
                    k=k, db_a=la, db_b=lb,
                    jaccard=round(jac, 6) if not np.isnan(jac) else np.nan))

    return pd.DataFrame(rows) if rows else pd.DataFrame()


# ══════════════════════════════════════════════════════════════════════
# Analysis 4: Cross-Universe Concordance
# ══════════════════════════════════════════════════════════════════════

def run_cross_universe_concordance(step7_dir: Path,
                                   universe_names: list) -> pd.DataFrame:
    """
    For each (comparison_type, db_a, db_b, metric, measure, k) tuple,
    check whether the finding is replicated across gene universes.
    """
    log.info("Cross-universe concordance across %d universes", len(universe_names))

    # Load all null_pvalues from Step 7
    pval_frames = []
    for uname in universe_names:
        p = step7_dir / uname / "null_pvalues.csv"
        if p.exists():
            df = pd.read_csv(p)
            pval_frames.append(df)
    if not pval_frames:
        return pd.DataFrame()

    pv = pd.concat(pval_frames, ignore_index=True)

    group_cols = ["comparison_type", "db_a", "db_b", "metric", "measure", "k"]
    rows = []

    for key, grp in pv.groupby(group_cols):
        n_universes = grp["universe"].nunique()
        universes_tested = sorted(grp["universe"].unique())

        sig = grp[grp["p_value"] < 0.05]
        n_sig = sig["universe"].nunique()

        # Direction concordance: for correlation-type metrics,
        # check if observed > null_mean is consistent
        observed_vals = grp.set_index("universe")["observed"].to_dict()
        null_mean_vals = grp.set_index("universe")["null_mean"].to_dict()

        directions = {}
        for u in universes_tested:
            obs_v = observed_vals.get(u, np.nan)
            nm_v = null_mean_vals.get(u, np.nan)
            if np.isnan(obs_v) or np.isnan(nm_v):
                directions[u] = "NA"
            elif obs_v > nm_v:
                directions[u] = "above_null"
            else:
                directions[u] = "below_null"

        dir_values = [v for v in directions.values() if v != "NA"]
        if dir_values:
            most_common = max(set(dir_values), key=dir_values.count)
            n_concordant_dir = dir_values.count(most_common)
        else:
            most_common = "NA"
            n_concordant_dir = 0

        # Classification
        if n_sig >= 2 and n_concordant_dir >= 2:
            status = "replicated"
        elif n_sig == 1 and n_concordant_dir >= 2:
            status = "partially_replicated"
        elif n_concordant_dir < 2:
            status = "discordant"
        else:
            status = "not_significant"

        rows.append(dict(
            comparison_type=key[0], db_a=key[1], db_b=key[2],
            metric=key[3], measure=key[4], k=key[5],
            n_universes_tested=n_universes,
            universes=";".join(universes_tested),
            n_significant=n_sig,
            dominant_direction=most_common,
            n_concordant_direction=n_concordant_dir,
            status=status))

    return pd.DataFrame(rows) if rows else pd.DataFrame()


# ══════════════════════════════════════════════════════════════════════
# Universe runner + summary builder
# ══════════════════════════════════════════════════════════════════════

def build_summary(boot_df, lodo_df, sweep_df, conc_df,
                  universe_name: str = None) -> dict:
    """Build a compact summary dict for the pipeline log."""
    summary = {}
    if universe_name:
        summary["universe"] = universe_name

    # Bootstrap
    if not boot_df.empty:
        n_tests = len(boot_df)
        n_confirmed = int(boot_df["ci_excludes_null"].sum()) if "ci_excludes_null" in boot_df.columns else 0
        summary["bootstrap"] = {
            "n_tests": n_tests,
            "n_bootstrap_confirmed": n_confirmed,
            "fraction_confirmed": round(n_confirmed / n_tests, 4) if n_tests > 0 else 0
        }

    # LODO
    if not lodo_df.empty and "abs_change" in lodo_df.columns:
        valid = lodo_df.dropna(subset=["abs_change"])
        if not valid.empty:
            # Flag as fragile if dropping any single DB changes metric by > 50%
            fragile = valid[valid["abs_change"] > 0.5 * valid["full_set_value"].abs()]
            summary["lodo"] = {
                "n_tests": len(valid),
                "n_fragile": len(fragile),
                "max_abs_change": round(float(valid["abs_change"].max()), 4),
                "mean_abs_change": round(float(valid["abs_change"].mean()), 4)
            }

    # Hub sweep
    if not sweep_df.empty:
        summary["hub_threshold_sweep"] = {
            "k_values_tested": HUB_K_SWEEP,
            "n_rows": len(sweep_df)
        }

    # Concordance
    if not conc_df.empty:
        counts = conc_df["status"].value_counts().to_dict()
        summary["cross_universe_concordance"] = {
            "n_findings": len(conc_df),
            "replicated": counts.get("replicated", 0),
            "partially_replicated": counts.get("partially_replicated", 0),
            "discordant": counts.get("discordant", 0),
            "not_significant": counts.get("not_significant", 0)
        }

    return summary


def run_universe(step2_dir: Path, step5_dir: Path, step6_dir: Path,
                 step7_dir: Path, universe_name: str,
                 universe_file: Path, outdir: Path) -> dict:
    """Execute all four robustness analyses for one gene universe."""
    udir = outdir / universe_name
    udir.mkdir(parents=True, exist_ok=True)
    log.info("=" * 60)
    log.info("Universe: %s", universe_name)
    log.info("=" * 60)

    universe = load_universe(universe_file)
    log.info("  Universe size: %d genes", len(universe))

    # ── Load networks ──────────────────────────────────────────────
    log.info("Loading structural (undirected) networks …")
    graphs_struct = {}
    for label, (fname, _) in STRUCTURAL_NETWORKS.items():
        G = load_network(step2_dir, fname, directed=False, universe=universe)
        graphs_struct[label] = G
        if G:
            log.info("  %-20s  %d nodes, %d edges", label,
                     G.number_of_nodes(), G.number_of_edges())

    log.info("Loading all networks …")
    graphs_all = {}
    for label, (fname, directed) in ALL_NETWORKS.items():
        G = load_network(step2_dir, fname, directed=directed, universe=universe)
        graphs_all[label] = G
        if G:
            log.info("  %-20s  %d nodes, %d edges  (directed=%s)",
                     label, G.number_of_nodes(), G.number_of_edges(),
                     G.is_directed())

    # ── Analysis 1: Bootstrap subsampling ──────────────────────────
    log.info("Analysis 1: Bootstrap gene-universe subsampling …")
    boot_df = run_bootstrap_subsampling(graphs_struct, graphs_all,
                                        universe, universe_name,
                                        step7_dir)
    if not boot_df.empty:
        boot_df.to_csv(udir / "bootstrap_ci.csv", index=False)
        log.info("  → %s  (%d rows)", udir / "bootstrap_ci.csv", len(boot_df))

    # ── Analysis 2: LODO stability ─────────────────────────────────
    log.info("Analysis 2: Leave-One-Database-Out stability …")
    lodo_df = run_lodo(graphs_struct, graphs_all,
                       universe_name, step6_dir)
    if not lodo_df.empty:
        lodo_df.to_csv(udir / "lodo_stability.csv", index=False)
        log.info("  → %s  (%d rows)", udir / "lodo_stability.csv", len(lodo_df))

    # ── Analysis 3: Hub-threshold sweep ────────────────────────────
    log.info("Analysis 3: Hub-threshold sensitivity sweep …")
    sweep_df = run_hub_threshold_sweep(graphs_all, universe_name)
    if not sweep_df.empty:
        sweep_df.to_csv(udir / "hub_threshold_sweep.csv", index=False)
        log.info("  → %s  (%d rows)", udir / "hub_threshold_sweep.csv", len(sweep_df))

    summary = build_summary(boot_df, lodo_df, sweep_df, pd.DataFrame(),
                            universe_name)
    return summary, boot_df, lodo_df, sweep_df


# ── CLI entry point ───────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Step 8 · Robustness & Sensitivity Analysis")

    ap.add_argument("--step2-dir", nargs="+", required=True,
                    help="Path(s) to Step 2 output directory for each universe")
    ap.add_argument("--step5-dir", nargs="+", required=True,
                    help="Path(s) to Step 5 output directory for each universe")
    ap.add_argument("--step6-dir", nargs="+", required=True,
                    help="Path(s) to Step 6 output directory for each universe")
    ap.add_argument("--step7-dir", type=str, required=True,
                    help="Root Step 7 output directory (contains per-universe subdirs)")
    ap.add_argument("--universe-name", nargs="+", required=True,
                    help="Short universe label(s)")
    ap.add_argument("--universe-file", nargs="+", required=True,
                    help="Gene-list .txt file(s) from Step 1")
    ap.add_argument("--outdir", type=str, default="./results/step8",
                    help="Root output directory (default: ./results/step8)")

    args = ap.parse_args()

    n = len(args.universe_name)
    if not (len(args.step2_dir) == len(args.step5_dir) ==
            len(args.step6_dir) == len(args.universe_file) == n):
        ap.error("--step2-dir, --step5-dir, --step6-dir, --universe-name, and "
                 "--universe-file must have the same number of values")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    step7_dir = Path(args.step7_dir)

    all_summaries = []

    for i in range(n):
        s2 = Path(args.step2_dir[i])
        s5 = Path(args.step5_dir[i])
        s6 = Path(args.step6_dir[i])
        name = args.universe_name[i]
        uf = Path(args.universe_file[i])

        summary, boot_df, lodo_df, sweep_df = run_universe(
            s2, s5, s6, step7_dir, name, uf, outdir)
        all_summaries.append(summary)

    # ── Analysis 4: Cross-universe concordance (combined) ─────────
    log.info("=" * 60)
    log.info("Analysis 4: Cross-universe concordance")
    log.info("=" * 60)
    conc_df = run_cross_universe_concordance(step7_dir, args.universe_name)
    if not conc_df.empty:
        conc_df.to_csv(outdir / "cross_universe_concordance.csv", index=False)
        log.info("  → %s  (%d rows)", outdir / "cross_universe_concordance.csv",
                 len(conc_df))

    # ── Master summary ────────────────────────────────────────────
    conc_summary = build_summary(pd.DataFrame(), pd.DataFrame(),
                                 pd.DataFrame(), conc_df)

    master = {
        "step": 8,
        "description": "Robustness & Sensitivity Analysis",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "parameters": {
            "n_bootstrap": N_BOOTSTRAP,
            "subsample_fraction": SUBSAMPLE_FRAC,
            "hub_k_sweep": HUB_K_SWEEP,
            "random_seed": RANDOM_SEED,
        },
        "per_universe": all_summaries,
        "cross_universe": conc_summary.get("cross_universe_concordance", {}),
    }

    summary_path = outdir / "robustness_summary.json"
    with open(summary_path, "w") as f:
        json.dump(master, f, indent=2, default=str)
    log.info("Summary → %s", summary_path)

    log.info("=" * 60)
    log.info("Step 8 complete.")
    log.info("=" * 60)


if __name__ == "__main__":
    main()
