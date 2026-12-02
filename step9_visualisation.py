#!/usr/bin/env python3
"""
Step 9 · Visualisation
========================
Cross-Resource Sensitivity Analysis Pipeline — Step 9 of 10

Generates publication-quality figures from Steps 4–8 outputs.
Four primary figure types (per the proposal):

  1. **Network overlay / topology comparison** (Figure 1)
     Side-by-side spring-layout plots of all five database-derived
     networks for a single gene universe, coloured by degree.  Plus a
     bar chart of global topology stats (nodes, edges, density,
     clustering, diameter) across all databases × universes.

  2. **Heatmap panel** (Figure 2)
     Three sub-panels per universe:
       a. DeltaCon distance heatmap (structural similarity)
       b. Spearman ρ heatmap (centrality rank correlation, one measure)
       c. Jaccard K=10 heatmap (hub overlap)

  3. **Bar chart: p-value significance** (Figure 3)
     Grouped bars showing −log₁₀(p-value) from Step 7 null models,
     coloured by comparison type (structural / centrality / jaccard),
     with a horizontal line at −log₁₀(0.05).

  4. **Violin plot: null distributions** (Figure 4)
     For selected metric–pair combinations, overlay the observed value
     (marker) on the permutation null distribution (violin), one panel
     per universe.

  Bonus figures from Step 8:
  5. **Bootstrap CI forest plot** (Figure 5)
  6. **Hub-threshold sweep line plot** (Figure 6)
  7. **Cross-universe concordance tile map** (Figure 7)

All figures saved as 300-dpi PNG + PDF.

Usage:
  python step9_visualisation.py \\
      --step2-dir  ./results/step2/hallmark_pi3k \\
                   ./results/step2/kegg_hsa04151 \\
                   ./results/step2/hallmark_dna_repair \\
      --step4-dir  ./results/step4 \\
      --step5-dir  ./results/step5/hallmark_pi3k \\
                   ./results/step5/kegg_hsa04151 \\
                   ./results/step5/hallmark_dna_repair \\
      --step6-dir  ./results/step6/hallmark_pi3k \\
                   ./results/step6/kegg_hsa04151 \\
                   ./results/step6/hallmark_dna_repair \\
      --step7-dir  ./results/step7 \\
      --step8-dir  ./results/step8 \\
      --universe-name hallmark_pi3k kegg_hsa04151 hallmark_dna_repair \\
      --universe-file ./results/step1/gene_universe_hallmark_pi3k_akt_mtor.txt \\
                      ./results/step1/gene_universe_kegg_hsa04151.txt \\
                      ./results/step1/gene_universe_hallmark_dna_repair.txt \\
      --outdir ./results/step9_figures

Requires: pip install matplotlib seaborn networkx pandas numpy scipy
"""

import argparse, json, logging, sys, warnings
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # headless backend
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import seaborn as sns
import networkx as nx

warnings.filterwarnings("ignore", category=UserWarning)

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S")
log = logging.getLogger("step9")


# ── Style ─────────────────────────────────────────────────────────────

PALETTE = {
    "Reactome":          "#2176AE",
    "KEGG (directed)":   "#57B8FF",
    "KEGG (undirected)": "#B66D0D",
    "STRING ≥0.400":     "#FBB13C",
    "STRING ≥0.700":     "#FE6847",
    # Step 8 labels (underscore form)
    "Reactome":          "#2176AE",
    "KEGG_directed":     "#57B8FF",
    "KEGG_undirected":   "#B66D0D",
    "STRING_400":        "#FBB13C",
    "STRING_700":        "#FE6847",
}

COMP_PALETTE = {
    "structural": "#2176AE",
    "centrality": "#FBB13C",
    "jaccard":    "#FE6847",
}

UNIVERSE_LABELS = {
    "hallmark_pi3k":      "PI3K/AKT/mTOR",
    "kegg_hsa04151":      "KEGG hsa04151",
    "hallmark_dna_repair":"DNA Repair",
}

DPI = 300


def setup_style():
    """Set publication-quality style defaults."""
    sns.set_context("paper", font_scale=1.1)
    sns.set_style("whitegrid", {
        "axes.edgecolor": ".3",
        "grid.linestyle": "--",
        "grid.alpha": 0.4,
    })
    plt.rcParams.update({
        "figure.dpi": DPI,
        "savefig.dpi": DPI,
        "savefig.bbox": "tight",
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
    })


def save_fig(fig, outdir, name):
    """Save figure as PNG and PDF."""
    for ext in ["png", "pdf"]:
        p = outdir / f"{name}.{ext}"
        fig.savefig(str(p), format=ext)
    log.info("  → %s.{png,pdf}", outdir / name)
    plt.close(fig)


def load_universe(path: Path) -> set:
    return {g.strip() for g in path.read_text().splitlines() if g.strip()}


def load_network(step2_dir: Path, fname: str,
                 directed: bool, universe: set):
    p = step2_dir / fname
    if not p.exists():
        return None
    G = nx.read_graphml(str(p))
    if not directed and G.is_directed():
        G = G.to_undirected()
    keep = set(G.nodes()) & universe
    G = G.subgraph(keep).copy()
    return G if G.number_of_nodes() > 0 else None


ALL_NETWORKS = {
    "Reactome":          ("network_reactome.graphml",         False),
    "KEGG (directed)":   ("network_kegg_directed.graphml",    True),
    "KEGG (undirected)": ("network_kegg_undirected.graphml",  False),
    "STRING ≥0.400":     ("network_string_400.graphml",       False),
    "STRING ≥0.700":     ("network_string_700.graphml",       False),
}


# ══════════════════════════════════════════════════════════════════════
# Figure 1: Network overlay / topology comparison
# ══════════════════════════════════════════════════════════════════════

def fig1_network_overlay(step2_dirs, universe_names, universe_files, outdir):
    """Side-by-side spring layouts, one column per database, one row per universe."""
    log.info("Figure 1: Network overlay …")

    n_univ = len(universe_names)
    db_labels = list(ALL_NETWORKS.keys())
    n_db = len(db_labels)

    fig, axes = plt.subplots(n_univ, n_db,
                             figsize=(3.2 * n_db, 3 * n_univ))
    if n_univ == 1:
        axes = axes[np.newaxis, :]

    for i, (s2_dir, uname, uf) in enumerate(
            zip(step2_dirs, universe_names, universe_files)):
        universe = load_universe(uf)
        for j, db in enumerate(db_labels):
            ax = axes[i, j]
            fname, directed = ALL_NETWORKS[db]
            G = load_network(s2_dir, fname, directed, universe)
            if G is None or G.number_of_nodes() == 0:
                ax.text(0.5, 0.5, "No data", transform=ax.transAxes,
                        ha="center", va="center", fontsize=9, color="gray")
                ax.set_xlim(0, 1); ax.set_ylim(0, 1)
            else:
                # Use LCC for layout
                if G.is_directed():
                    comps = list(nx.weakly_connected_components(G))
                else:
                    comps = list(nx.connected_components(G))
                lcc_nodes = max(comps, key=len)
                Glcc = G.subgraph(lcc_nodes)

                pos = nx.spring_layout(Glcc, seed=42, k=1.5/np.sqrt(max(1, Glcc.number_of_nodes())))
                deg = dict(Glcc.degree())
                node_color = [deg[n] for n in Glcc.nodes()]

                nx.draw_networkx_edges(Glcc, pos, ax=ax, alpha=0.15,
                                       width=0.3, edge_color="#999999")
                sc = nx.draw_networkx_nodes(Glcc, pos, ax=ax,
                                            node_size=15,
                                            node_color=node_color,
                                            cmap=plt.cm.YlOrRd,
                                            linewidths=0.2,
                                            edgecolors="#333333")

                ax.text(0.02, 0.02,
                        f"n={Glcc.number_of_nodes()}, e={Glcc.number_of_edges()}",
                        transform=ax.transAxes, fontsize=6, color="#555")

            if i == 0:
                ax.set_title(db, fontsize=9, fontweight="bold")
            if j == 0:
                ax.set_ylabel(UNIVERSE_LABELS.get(uname, uname),
                              fontsize=9, fontweight="bold")
            ax.set_xticks([]); ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)

    fig.suptitle("Figure 1 — Database-Derived Networks (LCC, spring layout)",
                 fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, outdir, "fig1_network_overlay")


def fig1b_topology_bars(step4_dir, outdir):
    """Bar chart of global topology metrics across databases × universes."""
    log.info("Figure 1b: Topology bar chart …")

    # Try to load Step 4 summary CSV
    topo_path = step4_dir / "topology_summary.csv"
    if not topo_path.exists():
        # Try alternative names
        for alt in ["step4_topology.csv", "topology_metrics.csv",
                    "global_metrics.csv"]:
            alt_path = step4_dir / alt
            if alt_path.exists():
                topo_path = alt_path
                break

    if not topo_path.exists():
        log.warning("  Step 4 topology CSV not found at %s — skipping fig1b", step4_dir)
        return

    df = pd.read_csv(topo_path)
    log.info("  Loaded %d rows from %s", len(df), topo_path)

    # Detect column names (Step 4 may use various names)
    univ_col = None
    for c in ["gene_universe", "universe", "universe_name"]:
        if c in df.columns:
            univ_col = c
            break
    net_col = None
    for c in ["network", "database", "db"]:
        if c in df.columns:
            net_col = c
            break

    if univ_col is None or net_col is None:
        log.warning("  Cannot identify universe/network columns — skipping fig1b")
        return

    metrics = []
    for m in ["n_nodes", "n_edges", "density", "avg_clustering",
              "diameter", "avg_shortest_path", "transitivity"]:
        if m in df.columns:
            metrics.append(m)

    if not metrics:
        log.warning("  No topology metric columns found — skipping fig1b")
        return

    n_metrics = len(metrics)
    fig, axes = plt.subplots(1, n_metrics, figsize=(3.5 * n_metrics, 4))
    if n_metrics == 1:
        axes = [axes]

    for ax, metric in zip(axes, metrics):
        sub = df[[univ_col, net_col, metric]].dropna()
        if sub.empty:
            continue
        pivot = sub.pivot(index=net_col, columns=univ_col, values=metric)
        pivot.plot(kind="bar", ax=ax, width=0.7)
        ax.set_title(metric.replace("_", " ").title(), fontsize=9)
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=45)
        ax.legend(fontsize=6, title_fontsize=7)

    fig.suptitle("Figure 1b — Global Topology Metrics by Database × Universe",
                 fontsize=11, fontweight="bold")
    fig.tight_layout()
    save_fig(fig, outdir, "fig1b_topology_bars")


# ══════════════════════════════════════════════════════════════════════
# Figure 2: Heatmap panel (DeltaCon, Spearman, Jaccard)
# ══════════════════════════════════════════════════════════════════════

def fig2_heatmap_panel(step6_dirs, universe_names, outdir):
    """Three-column heatmap: DeltaCon | Spearman ρ (degree) | Jaccard K=10."""
    log.info("Figure 2: Heatmap panel …")

    n_univ = len(universe_names)
    fig, axes = plt.subplots(n_univ, 3, figsize=(14, 4 * n_univ))
    if n_univ == 1:
        axes = axes[np.newaxis, :]

    for i, (s6_dir, uname) in enumerate(zip(step6_dirs, universe_names)):
        s6 = Path(s6_dir)

        # DeltaCon heatmap
        ax = axes[i, 0]
        struct_path = s6 / "structural_distance.csv"
        if struct_path.exists():
            sdf = pd.read_csv(struct_path)
            _plot_pair_heatmap(sdf, "deltacon", ax,
                               title="DeltaCon" if i == 0 else "",
                               cmap="YlOrRd", vmin=0)
        else:
            ax.text(0.5, 0.5, "No data", transform=ax.transAxes,
                    ha="center", va="center")
        if i == 0:
            ax.set_title("DeltaCon Distance", fontsize=10, fontweight="bold")

        # Spearman ρ heatmap (degree centrality)
        ax = axes[i, 1]
        corr_path = s6 / "rank_correlation.csv"
        if corr_path.exists():
            cdf = pd.read_csv(corr_path)
            cdf_deg = cdf[cdf["measure"] == "degree"] if "measure" in cdf.columns else cdf
            _plot_pair_heatmap(cdf_deg, "spearman_rho", ax,
                               title="Spearman ρ (degree)" if i == 0 else "",
                               cmap="RdYlGn", vmin=-1, vmax=1, annot_fmt=".2f")
        else:
            ax.text(0.5, 0.5, "No data", transform=ax.transAxes,
                    ha="center", va="center")
        if i == 0:
            ax.set_title("Spearman ρ — Degree Centrality", fontsize=10, fontweight="bold")

        # Jaccard K=10 heatmap
        ax = axes[i, 2]
        jac_path = s6 / "hub_overlap_jaccard.csv"
        if jac_path.exists():
            jdf = pd.read_csv(jac_path)
            jdf_k10 = jdf[(jdf.get("k", pd.Series(dtype=int)) == 10) &
                          (jdf.get("measure", pd.Series(dtype=str)) == "degree")] \
                      if "k" in jdf.columns else jdf
            _plot_pair_heatmap(jdf_k10, "jaccard", ax,
                               title="Jaccard K=10 (degree)" if i == 0 else "",
                               cmap="YlGnBu", vmin=0, vmax=1, annot_fmt=".2f")
        else:
            ax.text(0.5, 0.5, "No data", transform=ax.transAxes,
                    ha="center", va="center")
        if i == 0:
            ax.set_title("Jaccard K=10 — Degree Hubs", fontsize=10, fontweight="bold")

        # Row label
        axes[i, 0].set_ylabel(UNIVERSE_LABELS.get(uname, uname),
                               fontsize=10, fontweight="bold")

    fig.suptitle("Figure 2 — Cross-Database Similarity Heatmaps",
                 fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, outdir, "fig2_heatmap_panel")


def _plot_pair_heatmap(df, value_col, ax, title="", cmap="YlOrRd",
                       vmin=None, vmax=None, annot_fmt=".3f"):
    """Build a symmetric heatmap from db_a/db_b pair data."""
    if df.empty or value_col not in df.columns:
        ax.text(0.5, 0.5, "No data", transform=ax.transAxes,
                ha="center", va="center")
        return

    # Build symmetric matrix
    dbs = sorted(set(df["db_a"].unique()) | set(df["db_b"].unique()))
    mat = pd.DataFrame(np.nan, index=dbs, columns=dbs)
    for _, row in df.iterrows():
        a, b = row["db_a"], row["db_b"]
        v = row[value_col]
        mat.loc[a, b] = v
        mat.loc[b, a] = v
    mat_arr = mat.to_numpy(copy=True)
    np.fill_diagonal(mat_arr, 0 if "distance" in value_col or "deltacon" in value_col
                      else 1)
    mat = pd.DataFrame(mat_arr, index=mat.index, columns=mat.columns)

    sns.heatmap(mat.astype(float), ax=ax, cmap=cmap,
                vmin=vmin, vmax=vmax,
                annot=True, fmt=annot_fmt, annot_kws={"size": 7},
                linewidths=0.5, linecolor="white",
                cbar_kws={"shrink": 0.7})
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=7)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=7)
    if title:
        ax.set_title(title, fontsize=9)


# ══════════════════════════════════════════════════════════════════════
# Figure 3: Bar chart — p-value significance (−log₁₀)
# ══════════════════════════════════════════════════════════════════════

def fig3_pvalue_bars(step7_dir, universe_names, outdir):
    """Grouped bars: −log₁₀(p) by comparison type, with significance line."""
    log.info("Figure 3: p-value bar chart …")

    n_univ = len(universe_names)
    fig, axes = plt.subplots(1, n_univ, figsize=(5 * n_univ, 5), sharey=True)
    if n_univ == 1:
        axes = [axes]

    for ax, uname in zip(axes, universe_names):
        pv_path = Path(step7_dir) / uname / "null_pvalues.csv"
        if not pv_path.exists():
            ax.text(0.5, 0.5, "No data", transform=ax.transAxes,
                    ha="center", va="center")
            ax.set_title(UNIVERSE_LABELS.get(uname, uname))
            continue

        pv = pd.read_csv(pv_path)
        pv = pv.dropna(subset=["p_value"])
        if pv.empty:
            ax.set_title(UNIVERSE_LABELS.get(uname, uname))
            continue

        # Clamp p=0 to a small value for log
        pv["p_clamped"] = pv["p_value"].clip(lower=1e-10)
        pv["neg_log10_p"] = -np.log10(pv["p_clamped"])

        # Create label: db_a vs db_b | metric
        pv["label"] = pv["db_a"].str[:8] + " v " + pv["db_b"].str[:8]
        if "measure" in pv.columns:
            pv.loc[pv["measure"].notna() & (pv["measure"] != ""), "label"] += \
                " | " + pv.loc[pv["measure"].notna() & (pv["measure"] != ""), "measure"]

        # Sort by comparison type then p-value
        pv = pv.sort_values(["comparison_type", "neg_log10_p"],
                            ascending=[True, False])

        colors = [COMP_PALETTE.get(ct, "#999") for ct in pv["comparison_type"]]
        y_pos = range(len(pv))

        ax.barh(y_pos, pv["neg_log10_p"], color=colors, height=0.7, alpha=0.85)
        ax.set_yticks(list(y_pos))
        ax.set_yticklabels(pv["label"], fontsize=5)
        ax.axvline(-np.log10(0.05), color="red", linestyle="--",
                   linewidth=1, label="p = 0.05")
        ax.set_xlabel("−log₁₀(p-value)")
        ax.set_title(UNIVERSE_LABELS.get(uname, uname), fontsize=10, fontweight="bold")
        ax.invert_yaxis()

    # Legend
    handles = [Patch(facecolor=c, label=k) for k, c in COMP_PALETTE.items()]
    handles.append(plt.Line2D([0], [0], color="red", linestyle="--", label="p = 0.05"))
    axes[-1].legend(handles=handles, fontsize=7, loc="lower right")

    fig.suptitle("Figure 3 — Statistical Significance of Cross-Database Differences",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    save_fig(fig, outdir, "fig3_pvalue_bars")


# ══════════════════════════════════════════════════════════════════════
# Figure 4: Violin plot — null distributions with observed overlay
# ══════════════════════════════════════════════════════════════════════

def fig4_violin_null_dist(step7_dir, universe_names, outdir):
    """Violin plots of null distributions overlaid with observed values."""
    log.info("Figure 4: Violin null-distribution plots …")

    # Pick a subset of tests to visualise (structural + a few centrality)
    for uname in universe_names:
        udir = Path(step7_dir) / uname
        pv_path = udir / "null_pvalues.csv"
        if not pv_path.exists():
            continue
        pv = pd.read_csv(pv_path).dropna(subset=["p_value"])
        if pv.empty:
            continue

        # Structural null distributions
        for null_file, comp_type, metric_col in [
            ("null_dist_structural.csv", "structural", "deltacon"),
            ("null_dist_centrality.csv", "centrality", "spearman_rho"),
        ]:
            null_path = udir / null_file
            if not null_path.exists():
                continue

            null_df = pd.read_csv(null_path)
            if null_df.empty or metric_col not in null_df.columns:
                continue

            # Get unique pairs
            if comp_type == "structural":
                pairs = null_df.groupby(["db_a", "db_b"]).size().reset_index()
                pairs = pairs[["db_a", "db_b"]].values.tolist()
            else:
                # Pick just 'degree' measure for centrality
                null_df = null_df[null_df.get("measure", pd.Series()) == "degree"] \
                    if "measure" in null_df.columns else null_df
                pairs = null_df.groupby(["db_a", "db_b"]).size().reset_index()
                pairs = pairs[["db_a", "db_b"]].values.tolist()

            if not pairs:
                continue

            n_pairs = min(len(pairs), 6)  # cap at 6 panels
            fig, axes = plt.subplots(1, n_pairs,
                                     figsize=(3 * n_pairs, 4),
                                     sharey=True)
            if n_pairs == 1:
                axes = [axes]

            for ax, (la, lb) in zip(axes, pairs[:n_pairs]):
                mask = (null_df["db_a"] == la) & (null_df["db_b"] == lb)
                vals = null_df.loc[mask, metric_col].dropna().values

                if len(vals) < 5:
                    ax.text(0.5, 0.5, "Too few", transform=ax.transAxes,
                            ha="center", va="center", fontsize=8)
                    continue

                parts = ax.violinplot([vals], positions=[0], showmeans=True,
                                      showextrema=True)
                for pc in parts.get("bodies", []):
                    pc.set_facecolor(COMP_PALETTE.get(comp_type, "#999"))
                    pc.set_alpha(0.5)

                # Overlay observed value
                obs_mask = (pv["comparison_type"] == comp_type) & \
                           (pv["db_a"] == la) & (pv["db_b"] == lb) & \
                           (pv["metric"] == metric_col)
                if "measure" in pv.columns and comp_type == "centrality":
                    obs_mask = obs_mask & (pv["measure"] == "degree")

                obs_vals = pv.loc[obs_mask, "observed"]
                if not obs_vals.empty:
                    obs_v = float(obs_vals.iloc[0])
                    ax.scatter([0], [obs_v], color="red", s=60, zorder=5,
                               marker="D", edgecolors="black", linewidths=0.5,
                               label=f"Observed ({obs_v:.3f})")
                    ax.legend(fontsize=6, loc="upper right")

                pair_label = f"{la[:10]}\nvs\n{lb[:10]}"
                ax.set_xticks([0])
                ax.set_xticklabels([pair_label], fontsize=6)
                ax.set_title(f"p = {pv.loc[obs_mask, 'p_value'].iloc[0]:.4f}"
                             if not pv.loc[obs_mask, "p_value"].empty else "",
                             fontsize=7)

            fig.suptitle(f"Figure 4 — Null Distribution: {metric_col} "
                         f"({UNIVERSE_LABELS.get(uname, uname)})",
                         fontsize=11, fontweight="bold")
            fig.tight_layout()
            save_fig(fig, outdir,
                     f"fig4_violin_{comp_type}_{uname}")


# ══════════════════════════════════════════════════════════════════════
# Figure 5: Bootstrap CI forest plot (from Step 8)
# ══════════════════════════════════════════════════════════════════════

def fig5_bootstrap_forest(step8_dir, universe_names, outdir):
    """Forest plot showing bootstrap CIs vs. null means."""
    log.info("Figure 5: Bootstrap CI forest plot …")

    for uname in universe_names:
        ci_path = Path(step8_dir) / uname / "bootstrap_ci.csv"
        if not ci_path.exists():
            log.info("  No bootstrap_ci.csv for %s — skipping", uname)
            continue

        ci = pd.read_csv(ci_path)
        if ci.empty:
            continue

        # Focus on structural metrics for a clean plot
        sub = ci[ci["comparison_type"] == "structural"].copy()
        if sub.empty:
            sub = ci.head(20).copy()

        sub["label"] = sub["db_a"].str[:8] + " v " + sub["db_b"].str[:8] + \
                       " | " + sub["metric"]

        fig, ax = plt.subplots(figsize=(8, max(3, 0.35 * len(sub))))
        y_pos = range(len(sub))

        for idx, (_, row) in enumerate(sub.iterrows()):
            color = "green" if row.get("ci_excludes_null", False) else "gray"
            ax.plot([row["ci_2_5"], row["ci_97_5"]], [idx, idx],
                    color=color, linewidth=2, solid_capstyle="round")
            ax.scatter([row["boot_median"]], [idx], color=color,
                      s=25, zorder=5)
            if not np.isnan(row.get("null_mean", np.nan)):
                ax.scatter([row["null_mean"]], [idx], color="red",
                          s=20, zorder=4, marker="x")

        ax.set_yticks(list(y_pos))
        ax.set_yticklabels(sub["label"], fontsize=6)
        ax.invert_yaxis()
        ax.set_xlabel("Metric value")
        ax.set_title(f"Figure 5 — Bootstrap 95% CIs ({UNIVERSE_LABELS.get(uname, uname)})",
                     fontsize=10, fontweight="bold")

        handles = [
            plt.Line2D([0], [0], color="green", lw=2, label="CI excludes null"),
            plt.Line2D([0], [0], color="gray", lw=2, label="CI includes null"),
            plt.Line2D([0], [0], marker="x", color="red", lw=0,
                       markersize=6, label="Null mean"),
        ]
        ax.legend(handles=handles, fontsize=7, loc="lower right")
        fig.tight_layout()
        save_fig(fig, outdir, f"fig5_bootstrap_ci_{uname}")


# ══════════════════════════════════════════════════════════════════════
# Figure 6: Hub-threshold sweep line plot (from Step 8)
# ══════════════════════════════════════════════════════════════════════

def fig6_hub_sweep(step8_dir, universe_names, outdir):
    """Line plot: Jaccard vs. K across database pairs."""
    log.info("Figure 6: Hub-threshold sweep …")

    for uname in universe_names:
        sweep_path = Path(step8_dir) / uname / "hub_threshold_sweep.csv"
        if not sweep_path.exists():
            log.info("  No hub_threshold_sweep.csv for %s — skipping", uname)
            continue

        sw = pd.read_csv(sweep_path)
        if sw.empty:
            continue

        # Focus on degree centrality
        sw_deg = sw[sw["measure"] == "degree"] if "measure" in sw.columns else sw
        if sw_deg.empty:
            sw_deg = sw

        pairs = sw_deg.groupby(["db_a", "db_b"]).size().reset_index()
        pairs = pairs[["db_a", "db_b"]].values.tolist()

        fig, ax = plt.subplots(figsize=(7, 4.5))

        for la, lb in pairs:
            mask = (sw_deg["db_a"] == la) & (sw_deg["db_b"] == lb)
            sub = sw_deg[mask].sort_values("k")
            label = f"{la[:8]} vs {lb[:8]}"
            ax.plot(sub["k"], sub["jaccard"], marker="o", markersize=4,
                    linewidth=1.5, label=label, alpha=0.8)

        ax.set_xlabel("Hub threshold K")
        ax.set_ylabel("Jaccard index")
        ax.set_title(f"Figure 6 — Hub-Threshold Sensitivity "
                     f"({UNIVERSE_LABELS.get(uname, uname)})",
                     fontsize=10, fontweight="bold")
        ax.legend(fontsize=5, ncol=2, loc="best")
        ax.set_xticks(sorted(sw_deg["k"].unique()))
        fig.tight_layout()
        save_fig(fig, outdir, f"fig6_hub_sweep_{uname}")


# ══════════════════════════════════════════════════════════════════════
# Figure 7: Cross-universe concordance tile map (from Step 8)
# ══════════════════════════════════════════════════════════════════════

def fig7_concordance_tile(step8_dir, outdir):
    """Tile map showing replicated / discordant findings."""
    log.info("Figure 7: Cross-universe concordance …")

    conc_path = Path(step8_dir) / "cross_universe_concordance.csv"
    if not conc_path.exists():
        log.info("  No cross_universe_concordance.csv — skipping fig7")
        return

    conc = pd.read_csv(conc_path)
    if conc.empty:
        return

    status_map = {
        "replicated": 3,
        "partially_replicated": 2,
        "not_significant": 1,
        "discordant": 0,
    }
    status_colors = ["#D32F2F", "#FFB74D", "#90A4AE", "#388E3C"]
    cmap = matplotlib.colors.ListedColormap(status_colors)

    conc["label"] = conc["db_a"].str[:8] + " v " + conc["db_b"].str[:8] + \
                    " | " + conc["metric"]
    if "measure" in conc.columns:
        mask = conc["measure"].notna() & (conc["measure"] != "")
        conc.loc[mask, "label"] += " | " + conc.loc[mask, "measure"]

    conc["status_num"] = conc["status"].map(status_map).fillna(1)

    # Group by comparison_type
    fig, ax = plt.subplots(figsize=(6, max(4, 0.3 * len(conc))))

    y_pos = range(len(conc))
    colors = [status_colors[int(v)] for v in conc["status_num"]]
    ax.barh(list(y_pos), [1] * len(conc), color=colors, height=0.8)

    ax.set_yticks(list(y_pos))
    ax.set_yticklabels(conc["label"], fontsize=5)
    ax.set_xticks([])
    ax.invert_yaxis()
    ax.set_title("Figure 7 — Cross-Universe Concordance of Findings",
                 fontsize=10, fontweight="bold")

    handles = [Patch(facecolor=status_colors[v], label=k)
               for k, v in sorted(status_map.items(), key=lambda x: x[1], reverse=True)]
    ax.legend(handles=handles, fontsize=7, loc="lower right")
    fig.tight_layout()
    save_fig(fig, outdir, "fig7_concordance_tile")


# ══════════════════════════════════════════════════════════════════════
# CLI
# ══════════════════════════════════════════════════════════════════════

def main():
    ap = argparse.ArgumentParser(
        description="Step 9 · Visualisation (publication figures)")

    ap.add_argument("--step2-dir", nargs="+", required=True)
    ap.add_argument("--step4-dir", type=str, default="./results/step4",
                    help="Step 4 topology results (single directory)")
    ap.add_argument("--step5-dir", nargs="+", required=True)
    ap.add_argument("--step6-dir", nargs="+", required=True)
    ap.add_argument("--step7-dir", type=str, required=True)
    ap.add_argument("--step8-dir", type=str, default="./results/step8")
    ap.add_argument("--universe-name", nargs="+", required=True)
    ap.add_argument("--universe-file", nargs="+", required=True)
    ap.add_argument("--outdir", type=str, default="./results/step9_figures")

    args = ap.parse_args()

    n = len(args.universe_name)
    if not (len(args.step2_dir) == len(args.step5_dir) ==
            len(args.step6_dir) == len(args.universe_file) == n):
        ap.error("--step2-dir, --step5-dir, --step6-dir, --universe-name, and "
                 "--universe-file must have the same number of values")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    setup_style()

    # ── Figure 1: Network overlay + topology bars ─────────────────
    fig1_network_overlay(
        [Path(d) for d in args.step2_dir],
        args.universe_name,
        [Path(f) for f in args.universe_file],
        outdir)

    fig1b_topology_bars(Path(args.step4_dir), outdir)

    # ── Figure 2: Heatmap panel ───────────────────────────────────
    fig2_heatmap_panel(
        [Path(d) for d in args.step6_dir],
        args.universe_name, outdir)

    # ── Figure 3: p-value bars ────────────────────────────────────
    fig3_pvalue_bars(Path(args.step7_dir), args.universe_name, outdir)

    # ── Figure 4: Violin null distributions ───────────────────────
    fig4_violin_null_dist(Path(args.step7_dir), args.universe_name, outdir)

    # ── Figure 5–7: Step 8 robustness figures ─────────────────────
    fig5_bootstrap_forest(Path(args.step8_dir), args.universe_name, outdir)
    fig6_hub_sweep(Path(args.step8_dir), args.universe_name, outdir)
    fig7_concordance_tile(Path(args.step8_dir), outdir)

    log.info("=" * 60)
    log.info("Step 9 complete.  All figures → %s", outdir)
    log.info("=" * 60)


if __name__ == "__main__":
    main()
