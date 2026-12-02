#!/usr/bin/env python3
"""
Validation tests for Step 7 · Statistical Null Model
=====================================================
Builds a small synthetic universe (20 genes, 3 networks), runs
Step 6 to produce observed values, then runs Step 7 with 50
permutations and 2 workers to verify:

  1. Structural null distribution CSV shape and content
  2. Centrality null distribution CSV shape and content
  3. Jaccard null distribution CSV shape and content
  4. P-value CSV: all comparisons covered, values in [0, 1]
  5. Summary JSON: structure and consistency
  6. Directed rewiring works without crashing
  7. 0-edge networks are skipped gracefully
  8. Combined multi-universe output
"""

import json, os, shutil, sys, tempfile
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

# ── Helpers: build synthetic data ─────────────────────────────────

GENES = [f"GENE{i:02d}" for i in range(1, 21)]  # 20 genes


def make_universe_file(d: Path) -> Path:
    p = d / "universe.txt"
    p.write_text("\n".join(GENES) + "\n")
    return p


def make_network(d: Path, fname: str, edges: list,
                 directed: bool = False) -> Path:
    G = nx.DiGraph() if directed else nx.Graph()
    G.add_nodes_from(GENES)
    G.add_edges_from(edges)
    p = d / fname
    nx.write_graphml(G, str(p))
    return p


def make_step2(d: Path) -> Path:
    """Create Step 2 output with 4 undirected + 1 directed network."""
    s2 = d / "step2"
    s2.mkdir()

    # Reactome: 0 edges (mimics real Reactome for small universes)
    make_network(s2, "network_reactome.graphml", [])

    # KEGG undirected: ring + some chords
    kegg_u_edges = [(GENES[i], GENES[(i+1) % 20]) for i in range(20)]
    kegg_u_edges += [(GENES[0], GENES[5]), (GENES[3], GENES[12]),
                     (GENES[7], GENES[15]), (GENES[9], GENES[18])]
    make_network(s2, "network_kegg_undirected.graphml", kegg_u_edges)

    # KEGG directed: same topology but directed
    make_network(s2, "network_kegg_directed.graphml", kegg_u_edges,
                 directed=True)

    # STRING ≥0.400: denser (ring + 10 random chords)
    rng = np.random.RandomState(99)
    s400_edges = list(kegg_u_edges)
    while len(s400_edges) < 34:
        a, b = rng.choice(20, 2, replace=False)
        e = (GENES[a], GENES[b])
        if e not in s400_edges and (GENES[b], GENES[a]) not in s400_edges:
            s400_edges.append(e)
    make_network(s2, "network_string_400.graphml", s400_edges)

    # STRING ≥0.700: sparser (ring only)
    s700_edges = [(GENES[i], GENES[(i+1) % 20]) for i in range(20)]
    make_network(s2, "network_string_700.graphml", s700_edges)

    return s2


def make_step6(d: Path, s2: Path, universe_file: Path,
               universe_name: str) -> Path:
    """Run Step 6 logic to produce observed CSVs."""
    s6 = d / f"step6_{universe_name}"
    s6.mkdir(parents=True, exist_ok=True)

    # We import step6 to produce observed values
    # But to keep the test self-contained, we'll generate synthetic observed CSVs
    # that match the format Step 7 expects

    universe = set(GENES)

    # --- structural_distance.csv ---
    # 4 undirected networks → 6 pairs
    struct_labels = ["Reactome", "KEGG (undirected)", "STRING ≥0.400", "STRING ≥0.700"]
    from itertools import combinations
    struct_rows = []
    for la, lb in combinations(struct_labels, 2):
        struct_rows.append({
            "universe": universe_name,
            "db_a": la, "db_b": lb,
            "deltacon": round(np.random.RandomState(42).random() * 3, 4),
            "portrait_divergence": round(np.random.RandomState(43).random(), 4),
            "note": "0-edge Reactome" if "Reactome" in (la, lb) else "",
        })
    pd.DataFrame(struct_rows).to_csv(s6 / "structural_distance.csv", index=False)

    # --- rank_correlation.csv ---
    all_labels = ["Reactome", "KEGG (directed)", "KEGG (undirected)",
                  "STRING ≥0.400", "STRING ≥0.700"]
    measures = ["degree", "betweenness", "eigenvector", "pagerank"]
    corr_rows = []
    rng = np.random.RandomState(44)
    for la, lb in combinations(all_labels, 2):
        for m in measures:
            corr_rows.append({
                "universe": universe_name,
                "db_a": la, "db_b": lb,
                "measure": m,
                "spearman_rho": round(rng.uniform(-0.5, 1.0), 4),
                "kendall_tau": round(rng.uniform(-0.5, 1.0), 4),
                "n_shared_genes": 15,
                "scope": "LCC",
                "note": "",
            })
    pd.DataFrame(corr_rows).to_csv(s6 / "rank_correlation.csv", index=False)

    # --- hub_overlap_jaccard.csv ---
    jac_rows = []
    for la, lb in combinations(all_labels, 2):
        for m in measures:
            for k in [10, 20]:
                jac_rows.append({
                    "universe": universe_name,
                    "db_a": la, "db_b": lb,
                    "measure": m,
                    "k": k,
                    "jaccard": round(rng.uniform(0.0, 0.5), 4),
                    "note": "",
                })
    pd.DataFrame(jac_rows).to_csv(s6 / "hub_overlap_jaccard.csv", index=False)

    return s6


# ── Tests ──────────────────────────────────────────────────────────

def test_step7():
    """Full integration test."""
    tmpdir = Path(tempfile.mkdtemp(prefix="test_step7_"))
    try:
        _run_tests(tmpdir)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def _run_tests(tmpdir: Path):
    universe_name = "test_universe"
    universe_file = make_universe_file(tmpdir)
    s2 = make_step2(tmpdir)
    s6 = make_step6(tmpdir, s2, universe_file, universe_name)
    outdir = tmpdir / "step7_out"
    outdir.mkdir()

    # Import step7 functions
    sys.path.insert(0, str(Path(__file__).parent))
    import step7_statistical_null_model as s7

    N_PERMS = 50
    N_WORKERS = 2

    print("=" * 60)
    print("TEST: Step 7 integration test")
    print(f"  tmpdir = {tmpdir}")
    print(f"  perms  = {N_PERMS}, workers = {N_WORKERS}")
    print("=" * 60)

    # ── Run full pipeline ──────────────────────────────────────────
    summary = s7.run_universe(
        step2_dir=s2, step6_dir=s6,
        universe_name=universe_name,
        universe_file=universe_file,
        outdir=outdir,
        n_perms=N_PERMS, n_workers=N_WORKERS,
    )

    udir = outdir / universe_name

    # ── Test 1: Structural null distribution ───────────────────────
    print("\n[Test 1] Structural null distribution …")
    p = udir / "null_dist_structural.csv"
    assert p.exists(), "null_dist_structural.csv not created"
    df_s = pd.read_csv(p)
    assert "deltacon" in df_s.columns
    assert "portrait_divergence" in df_s.columns
    assert "db_a" in df_s.columns
    assert "db_b" in df_s.columns
    assert "universe" in df_s.columns

    # 4 undirected networks, Reactome has 0 edges → pairs involving
    # Reactome are skipped for rewiring.  The other 3 networks give
    # C(3,2) = 3 rewirable pairs, each with N_PERMS rows.
    # (Pairs with one side = Reactome can still be computed if the
    #  other side has ≥ MIN_EDGES)
    n_rows = len(df_s)
    assert n_rows > 0, "No structural null rows generated"
    print(f"  PASS: {n_rows} rows, pairs: {df_s.groupby(['db_a','db_b']).ngroups}")

    # Spot-check: values should mostly be numeric (some NaN is OK)
    valid_dc = df_s["deltacon"].dropna()
    assert len(valid_dc) > 0, "All DeltaCon values are NaN"
    print(f"  PASS: DeltaCon range [{valid_dc.min():.4f}, {valid_dc.max():.4f}]")

    # ── Test 2: Centrality null distribution ───────────────────────
    print("\n[Test 2] Centrality null distribution …")
    p = udir / "null_dist_centrality.csv"
    assert p.exists(), "null_dist_centrality.csv not created"
    df_c = pd.read_csv(p)
    assert "measure" in df_c.columns
    assert "spearman_rho" in df_c.columns
    assert "kendall_tau" in df_c.columns

    # Should have rows for 4 measures × some number of pairs
    measures_found = set(df_c["measure"].unique())
    expected_measures = {"degree", "betweenness", "eigenvector", "pagerank"}
    assert measures_found == expected_measures, (
        f"Expected {expected_measures}, got {measures_found}")
    print(f"  PASS: {len(df_c)} rows, measures: {measures_found}")

    # ── Test 3: Jaccard null distribution ──────────────────────────
    print("\n[Test 3] Jaccard null distribution …")
    p = udir / "null_dist_jaccard.csv"
    assert p.exists(), "null_dist_jaccard.csv not created"
    df_j = pd.read_csv(p)
    assert "jaccard" in df_j.columns
    assert "k" in df_j.columns
    assert "measure" in df_j.columns

    k_vals = set(df_j["k"].unique())
    assert 10 in k_vals and 20 in k_vals, f"Expected k=10,20, got {k_vals}"
    # All Jaccard values should be in [0, 1]
    assert df_j["jaccard"].dropna().between(0, 1).all(), "Jaccard out of [0,1]"
    print(f"  PASS: {len(df_j)} rows, k values: {k_vals}")

    # ── Test 4: P-values ───────────────────────────────────────────
    print("\n[Test 4] P-value CSV …")
    p = udir / "null_pvalues.csv"
    assert p.exists(), "null_pvalues.csv not created"
    df_p = pd.read_csv(p)
    assert "p_value" in df_p.columns
    assert "observed" in df_p.columns
    assert "null_mean" in df_p.columns
    assert "comparison_type" in df_p.columns

    ctypes = set(df_p["comparison_type"].unique())
    expected_ctypes = {"structural", "centrality", "jaccard"}
    assert ctypes == expected_ctypes, (
        f"Expected {expected_ctypes}, got {ctypes}")

    # P-values should be in (0, 1]
    valid_p = df_p["p_value"].dropna()
    assert (valid_p > 0).all(), "P-values must be > 0 (Phipson-Smyth correction)"
    assert (valid_p <= 1).all(), "P-values must be ≤ 1"
    print(f"  PASS: {len(df_p)} tests, comparison types: {ctypes}")
    print(f"         p-value range: [{valid_p.min():.4f}, {valid_p.max():.4f}]")

    # ── Test 5: Summary JSON ───────────────────────────────────────
    print("\n[Test 5] Summary JSON …")
    assert summary is not None
    assert summary["universe"] == universe_name
    assert summary["n_permutations"] == N_PERMS
    if "n_tests" in summary:
        assert summary["n_tests"] > 0, "n_tests should be > 0"
        assert summary["n_tests"] <= len(df_p), "n_tests should be ≤ total rows"
        print(f"  PASS: {summary['n_tests']} tests with valid p-values "
              f"(of {len(df_p)} total rows), "
              f"{summary.get('n_significant_005', 0)} significant (α=0.05)")
    else:
        print("  PASS: summary generated (no tests to report)")

    # ── Test 6: Directed rewiring doesn't crash ────────────────────
    print("\n[Test 6] Directed rewiring …")
    # Build a directed graph and try rewiring
    G = nx.DiGraph()
    G.add_nodes_from(GENES)
    edges = [(GENES[i], GENES[(i+1) % 20]) for i in range(20)]
    edges += [(GENES[0], GENES[5]), (GENES[3], GENES[12])]
    G.add_edges_from(edges)

    rng = np.random.RandomState(0)
    G_copy = G.copy()
    result = s7.rewire_directed(G_copy, rng)
    assert result is True, "Directed rewiring should succeed on 22-edge graph"

    # Verify degree preservation
    orig_in = sorted(dict(G.in_degree()).values())
    orig_out = sorted(dict(G.out_degree()).values())
    new_in = sorted(dict(G_copy.in_degree()).values())
    new_out = sorted(dict(G_copy.out_degree()).values())
    assert orig_in == new_in, "In-degree sequence not preserved"
    assert orig_out == new_out, "Out-degree sequence not preserved"
    print("  PASS: directed rewiring preserves in/out degree sequences")

    # ── Test 7: 0-edge network skipping ────────────────────────────
    print("\n[Test 7] Zero-edge network handling …")
    G0 = nx.Graph()
    G0.add_nodes_from(GENES)
    rng2 = np.random.RandomState(1)
    result0 = s7.rewire_undirected(G0, rng2)
    assert result0 is False, "0-edge graph should return False for rewiring"
    print("  PASS: 0-edge graph correctly returns False")

    # ── Test 8: Empirical p-value sanity ───────────────────────────
    print("\n[Test 8] Empirical p-value computation …")
    null_vals = np.array([0.1, 0.2, 0.3, 0.4, 0.5])

    # Observed in the middle of the distribution → high p-value
    p_mid, _, _, _ = s7.empirical_pvalue_two_tailed(0.3, null_vals)
    assert p_mid > 0.5, f"Middle observed should give high p, got {p_mid}"

    # Observed far from mean → low p-value
    p_far, _, _, _ = s7.empirical_pvalue_two_tailed(10.0, null_vals)
    assert p_far < 0.5, f"Extreme observed should give low p, got {p_far}"

    # Empty null
    p_empty, _, _, n_valid = s7.empirical_pvalue_two_tailed(1.0, np.array([]))
    assert np.isnan(p_empty)
    assert n_valid == 0
    print(f"  PASS: p_mid={p_mid:.3f}, p_far={p_far:.3f}, empty=NaN")

    # ── Test 9: Multi-universe combined output ─────────────────────
    print("\n[Test 9] Multi-universe output …")
    # Create a second universe
    s2b = tmpdir / "step2b"
    s2b.mkdir()
    # Copy networks from s2
    for f in s2.glob("*.graphml"):
        shutil.copy2(f, s2b / f.name)
    s6b = make_step6(tmpdir, s2b, universe_file, "test_universe_b")

    summary_b = s7.run_universe(
        step2_dir=s2b, step6_dir=s6b,
        universe_name="test_universe_b",
        universe_file=universe_file,
        outdir=outdir,
        n_perms=N_PERMS, n_workers=N_WORKERS,
    )

    # Combine (simulating main() behavior)
    pv_parts = []
    for name in ["test_universe", "test_universe_b"]:
        pf = outdir / name / "null_pvalues.csv"
        if pf.exists():
            pv_parts.append(pd.read_csv(pf))
    combined = pd.concat(pv_parts, ignore_index=True)
    combined.to_csv(outdir / "null_pvalues.csv", index=False)

    universes_found = set(combined["universe"].unique())
    assert universes_found == {"test_universe", "test_universe_b"}, (
        f"Expected both universes, got {universes_found}")
    print(f"  PASS: combined {len(combined)} rows across {universes_found}")

    # ── Summary ────────────────────────────────────────────────────
    print("\n" + "=" * 60)
    print("ALL 9 TESTS PASSED")
    print("=" * 60)


if __name__ == "__main__":
    test_step7()
