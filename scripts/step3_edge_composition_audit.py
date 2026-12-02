#!/usr/bin/env python3
"""
Step 3 · Edge-Type Composition Audit
======================================
Cross-Resource Sensitivity Analysis Pipeline — Step 3 of 10

Reads the annotated edge lists produced by Step 2 and builds the formal
harmonised edge-evidence composition table.  Reports per-database,
per-gene-universe fractions for each of the five harmonised categories,
tests whether evidence-class distributions differ significantly across
databases (chi-squared), and produces the composition CSV that serves as
the interpretive covariate for downstream topology and centrality
divergence (Steps 4–6).

Harmonised categories (defined a priori in the proposal):
  1. curated-interaction
  2. metabolic-linkage
  3. regulatory
  4. expression-association
  5. literature-derived

Each edge may belong to ≥1 category (categories are not mutually
exclusive), so category fractions can sum to >1.0 for a database.

Usage:
  python step3_edge_composition_audit.py \\
      --step2-dir ./results/step2/hallmark_pi3k \\
      --universe-name hallmark_pi3k \\
      --outdir ./results/step3

  # or audit all three universes in one pass:
  python step3_edge_composition_audit.py \\
      --step2-dir ./results/step2/hallmark_pi3k \\
                  ./results/step2/kegg_hsa04151 \\
                  ./results/step2/hallmark_dna_repair \\
      --universe-name hallmark_pi3k kegg_hsa04151 hallmark_dna_repair \\
      --outdir ./results/step3

Requires: pip install pandas scipy
"""

import argparse, json, logging, sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import numpy as np

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S")
log = logging.getLogger("step3")

# ── constants ────────────────────────────────────────────────────────

HARMONISED = [
    "curated-interaction",
    "metabolic-linkage",
    "regulatory",
    "expression-association",
    "literature-derived",
]

# Which raw types map to which category — documentation reference
# (the actual mapping is applied in Step 2; here we only read the
# harmonised labels already assigned to each edge).
MAPPING_DOCS = {
    "curated-interaction": (
        "Reactome reaction/complex co-participation, KEGG PPrel, "
        "STRING database/experiments/neighborhood/fusion channels"
    ),
    "metabolic-linkage": (
        "Reactome shared-metabolite reactions, KEGG ECrel/PCrel, "
        "STRING co-occurrence channel"
    ),
    "regulatory": (
        "KEGG GErel activation/inhibition, "
        "Reactome regulatory events where annotated"
    ),
    "expression-association": (
        "STRING coexpression channel"
    ),
    "literature-derived": (
        "STRING textmining channel, "
        "Reactome literature-evidence-tagged edges"
    ),
}


# ── core audit ───────────────────────────────────────────────────────

def load_annotated_edges(step2_dir: Path) -> pd.DataFrame:
    """Load edges_all_annotated.csv from a Step 2 output directory."""
    path = step2_dir / "edges_all_annotated.csv"
    if not path.exists():
        raise FileNotFoundError(f"Missing {path} — run Step 2 first")
    df = pd.read_csv(path)
    log.info("Loaded %d annotated edges from %s", len(df), path)
    return df


def build_composition_table(df: pd.DataFrame, universe_name: str) -> pd.DataFrame:
    """
    Build the per-database, per-category composition table.

    Each edge may carry ≥1 harmonised category (semicolon-separated in
    the 'harmonised' column), so a single edge can increment multiple
    category counts.  Fractions are relative to total edge count per
    database and can therefore sum to >1.0.
    """
    rows = []

    for db in sorted(df["database"].unique()):
        sub = df[df["database"] == db]
        total = len(sub)

        for cat in HARMONISED:
            # edge belongs to category if 'harmonised' field contains it
            mask = sub["harmonised"].fillna("").str.contains(cat, regex=False)
            n = int(mask.sum())
            rows.append({
                "gene_universe": universe_name,
                "database": db,
                "harmonised_category": cat,
                "edge_count": n,
                "total_edges": total,
                "fraction": round(n / total, 4) if total else 0.0,
            })

        # also record how many edges have NO harmonised label
        unlabelled = sub["harmonised"].fillna("").str.strip().eq("").sum()
        rows.append({
            "gene_universe": universe_name,
            "database": db,
            "harmonised_category": "_unlabelled",
            "edge_count": int(unlabelled),
            "total_edges": total,
            "fraction": round(unlabelled / total, 4) if total else 0.0,
        })

    return pd.DataFrame(rows)


def compute_chi_squared(comp: pd.DataFrame, universe_name: str) -> dict:
    """
    Chi-squared test of independence: do the five-category distributions
    differ significantly across databases?

    Constructs a contingency table (databases × categories) of raw counts
    and runs scipy.stats.chi2_contingency.

    Only meaningful when ≥2 databases are present and ≥2 categories have
    non-zero counts.
    """
    from scipy.stats import chi2_contingency

    sub = comp[(comp["gene_universe"] == universe_name) &
               (comp["harmonised_category"] != "_unlabelled")]
    dbs = sorted(sub["database"].unique())
    if len(dbs) < 2:
        return {"note": "fewer than 2 databases — chi-squared not applicable"}

    # Build contingency table: rows = databases, cols = categories
    table = []
    for db in dbs:
        row = []
        for cat in HARMONISED:
            cell = sub[(sub["database"] == db) &
                       (sub["harmonised_category"] == cat)]
            row.append(int(cell["edge_count"].values[0]) if len(cell) else 0)
        table.append(row)

    table = np.array(table)

    # Drop columns that are all zero (chi2 fails on them)
    nonzero_cols = table.sum(axis=0) > 0
    if nonzero_cols.sum() < 2:
        return {"note": "fewer than 2 non-zero categories — chi-squared not applicable"}
    table_trimmed = table[:, nonzero_cols]
    cats_used = [c for c, nz in zip(HARMONISED, nonzero_cols) if nz]

    chi2, p, dof, expected = chi2_contingency(table_trimmed)

    return {
        "gene_universe": universe_name,
        "databases": dbs,
        "categories_tested": cats_used,
        "contingency_table": table_trimmed.tolist(),
        "chi2": round(float(chi2), 4),
        "p_value": float(p),
        "dof": int(dof),
        "interpretation": (
            "Evidence-class distributions differ significantly across databases"
            if p < 0.05 else
            "No significant difference in evidence-class distributions"
        ),
    }


def build_pairwise_distribution_distance(comp: pd.DataFrame,
                                          universe_name: str) -> pd.DataFrame:
    """
    Jensen-Shannon divergence between each database pair's category
    distributions.  This is a distributional complement to the chi-squared
    global test — it tells you which pair of databases is most / least
    similar in their edge-evidence makeup.
    """
    from scipy.spatial.distance import jensenshannon

    sub = comp[(comp["gene_universe"] == universe_name) &
               (comp["harmonised_category"] != "_unlabelled")]
    dbs = sorted(sub["database"].unique())
    rows = []

    for i, db_a in enumerate(dbs):
        for db_b in dbs[i+1:]:
            vec_a = []
            vec_b = []
            for cat in HARMONISED:
                fa = sub[(sub["database"] == db_a) &
                         (sub["harmonised_category"] == cat)]["fraction"].values
                fb = sub[(sub["database"] == db_b) &
                         (sub["harmonised_category"] == cat)]["fraction"].values
                vec_a.append(float(fa[0]) if len(fa) else 0.0)
                vec_b.append(float(fb[0]) if len(fb) else 0.0)

            # Normalise to proper probability distributions for JSD
            sa, sb = sum(vec_a), sum(vec_b)
            if sa > 0:
                vec_a = [v / sa for v in vec_a]
            if sb > 0:
                vec_b = [v / sb for v in vec_b]

            jsd = jensenshannon(vec_a, vec_b) if sa > 0 and sb > 0 else float("nan")

            rows.append({
                "gene_universe": universe_name,
                "database_A": db_a,
                "database_B": db_b,
                "jsd_edge_composition": round(float(jsd), 4),
                **{f"frac_{cat}_A": a for cat, a in zip(HARMONISED, vec_a)},
                **{f"frac_{cat}_B": b for cat, b in zip(HARMONISED, vec_b)},
            })

    return pd.DataFrame(rows)


def build_string_threshold_comparison(df: pd.DataFrame,
                                       universe_name: str) -> pd.DataFrame:
    """
    If STRING edges have above_400 / above_700 columns, compare
    composition at the two thresholds.  This is an internal STRING
    sensitivity check — does the evidence-class mix change when you
    tighten from 0.400 to 0.700?
    """
    if "above_700" not in df.columns:
        return pd.DataFrame()

    string = df[df["database"] == "STRING"].copy()
    if string.empty:
        return pd.DataFrame()

    rows = []
    for label, mask in [("STRING_≥0.400", string["above_400"].fillna(True)),
                        ("STRING_≥0.700", string["above_700"].fillna(False).astype(bool))]:
        sub = string[mask]
        total = len(sub)
        for cat in HARMONISED:
            n = int(sub["harmonised"].fillna("").str.contains(cat, regex=False).sum())
            rows.append({
                "gene_universe": universe_name,
                "threshold": label,
                "harmonised_category": cat,
                "edge_count": n,
                "total_edges": total,
                "fraction": round(n / total, 4) if total else 0.0,
            })

    return pd.DataFrame(rows)


# ── main ─────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description="Step 3: Edge-Type Composition Audit")
    ap.add_argument("--step2-dir", nargs="+", required=True,
                    help="One or more Step 2 output directories")
    ap.add_argument("--universe-name", nargs="+", required=True,
                    help="Matching slugs for each --step2-dir")
    ap.add_argument("--outdir", default="./results/step3")
    args = ap.parse_args()

    if len(args.step2_dir) != len(args.universe_name):
        log.error("--step2-dir and --universe-name must have the same number of entries")
        return 1

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    log.info("Output → %s", out.resolve())

    all_comp = []
    all_chi2 = []
    all_jsd = []
    all_string_thr = []

    for step2_dir, uname in zip(args.step2_dir, args.universe_name):
        log.info("═" * 55)
        log.info("UNIVERSE: %s  (%s)", uname, step2_dir)
        log.info("═" * 55)

        df = load_annotated_edges(Path(step2_dir))

        # 1. composition table
        comp = build_composition_table(df, uname)
        all_comp.append(comp)

        log.info("\nComposition table (%s):", uname)
        for db in sorted(comp["database"].unique()):
            db_rows = comp[(comp["database"] == db) &
                           (comp["harmonised_category"] != "_unlabelled")]
            total = db_rows["total_edges"].iloc[0] if len(db_rows) else 0
            log.info("  %s (%d edges):", db, total)
            for _, r in db_rows.iterrows():
                bar = "█" * int(r["fraction"] * 30)
                log.info("    %-24s  %4d  %5.1f%%  %s",
                         r["harmonised_category"], r["edge_count"],
                         r["fraction"] * 100, bar)

        # 2. chi-squared
        chi2 = compute_chi_squared(comp, uname)
        all_chi2.append(chi2)
        if "chi2" in chi2:
            log.info("\nChi-squared test: χ²=%.2f, p=%.2e, dof=%d → %s",
                     chi2["chi2"], chi2["p_value"], chi2["dof"],
                     chi2["interpretation"])

        # 3. pairwise JSD
        jsd = build_pairwise_distribution_distance(comp, uname)
        all_jsd.append(jsd)
        if not jsd.empty:
            log.info("\nPairwise JSD (edge-composition similarity):")
            for _, r in jsd.iterrows():
                log.info("  %s vs %s: JSD = %.4f",
                         r["database_A"], r["database_B"],
                         r["jsd_edge_composition"])

        # 4. STRING threshold comparison
        sthr = build_string_threshold_comparison(df, uname)
        all_string_thr.append(sthr)
        if not sthr.empty:
            log.info("\nSTRING threshold composition shift:")
            for thr in sthr["threshold"].unique():
                sub = sthr[sthr["threshold"] == thr]
                log.info("  %s:", thr)
                for _, r in sub.iterrows():
                    log.info("    %-24s  %5.1f%%", r["harmonised_category"],
                             r["fraction"] * 100)

    # ── save outputs ──

    # combined composition table
    df_comp = pd.concat(all_comp, ignore_index=True)
    df_comp.to_csv(out / "edge_composition_table.csv", index=False)
    log.info("\nSaved edge_composition_table.csv (%d rows)", len(df_comp))

    # pivot: databases as columns, categories as rows (per universe)
    for uname in args.universe_name:
        sub = df_comp[(df_comp["gene_universe"] == uname) &
                      (df_comp["harmonised_category"] != "_unlabelled")]
        if sub.empty:
            continue
        pivot = sub.pivot_table(index="harmonised_category",
                                columns="database",
                                values="fraction", fill_value=0.0)
        pivot.to_csv(out / f"composition_pivot_{uname}.csv")

    # pairwise JSD
    df_jsd = pd.concat(all_jsd, ignore_index=True)
    if not df_jsd.empty:
        df_jsd.to_csv(out / "pairwise_jsd_composition.csv", index=False)
        log.info("Saved pairwise_jsd_composition.csv")

    # STRING threshold comparison
    df_sthr = pd.concat(all_string_thr, ignore_index=True)
    if not df_sthr.empty:
        df_sthr.to_csv(out / "string_threshold_composition.csv", index=False)
        log.info("Saved string_threshold_composition.csv")

    # summary JSON
    summary = {
        "step": "03_edge_composition_audit",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "gene_universes": args.universe_name,
        "harmonised_categories": HARMONISED,
        "category_definitions": MAPPING_DOCS,
        "chi_squared_tests": all_chi2,
        "note": (
            "Categories are not mutually exclusive — a single edge may "
            "belong to ≥1 category, so per-database fractions can sum "
            "to >1.0.  The chi-squared test uses raw counts (each edge "
            "counted once per category it belongs to)."
        ),
        "files": [f.name for f in out.iterdir() if f.is_file()],
    }
    (out / "step3_summary.json").write_text(json.dumps(summary, indent=2))

    log.info("\n✓  Step 3 complete → %s", out.resolve())
    return 0


if __name__ == "__main__":
    sys.exit(main())
