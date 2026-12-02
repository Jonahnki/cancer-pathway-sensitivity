#!/usr/bin/env python3
"""
Step 2 · Per-Database Network Reconstruction
=============================================
Reads gene-universe .txt files produced by Step 1 and builds one network
per database (Reactome, KEGG, STRING) with the fixed node set held
identical and only edges allowed to vary.

Run once per gene universe:

  python step2_run.py --universe ./results/step1/gene_universe_hallmark_pi3k_akt_mtor.txt \
                      --name hallmark_pi3k --outdir ./results/step2

  python step2_run.py --universe ./results/step1/gene_universe_kegg_hsa04151.txt \
                      --name kegg_hsa04151 --outdir ./results/step2

  python step2_run.py --universe ./results/step1/gene_universe_hallmark_dna_repair.txt \
                      --name hallmark_dna_repair --outdir ./results/step2

Requires: pip install pandas requests networkx mygene
Optional: pip install lxml   (faster XML parsing)

Skip a database if its API is unreachable:
  --skip-reactome  --skip-kegg  --skip-string
"""

import argparse, json, logging, sys, time, re
import xml.etree.ElementTree as ET
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import networkx as nx
import pandas as pd
import requests

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S")
log = logging.getLogger("step2")

# ── constants ────────────────────────────────────────────────────────

HARMONISED = [
    "curated-interaction",
    "metabolic-linkage",
    "regulatory",
    "expression-association",
    "literature-derived",
]

KEGG_MAP = {
    "PPrel": ["curated-interaction"],
    "ECrel": ["metabolic-linkage"],
    "GErel": ["regulatory"],
    "PCrel": ["metabolic-linkage"],
}

STRING_MAP = {
    "neighborhood":              ["curated-interaction"],
    "neighborhood_transferred":  ["curated-interaction"],
    "fusion":                    ["curated-interaction"],
    "cooccurence":               ["metabolic-linkage"],
    "homology":                  ["curated-interaction"],
    "coexpression":              ["expression-association"],
    "coexpression_transferred":  ["expression-association"],
    "experiments":               ["curated-interaction"],
    "experiments_transferred":   ["curated-interaction"],
    "database":                  ["curated-interaction"],
    "database_transferred":      ["curated-interaction"],
    "textmining":                ["literature-derived"],
    "textmining_transferred":    ["literature-derived"],
}

KEGG_DELAY = 0.12          # seconds between KEGG REST calls
STRING_BATCH = 2000         # max proteins per STRING request


# ── helpers ──────────────────────────────────────────────────────────

def load_universe(path: str) -> set:
    genes = {l.strip() for l in open(path) if l.strip() and not l.startswith("#")}
    log.info("Gene universe: %d genes from %s", len(genes), path)
    return genes


def harmonise(raw_types: list, mapping: dict) -> list:
    cats = set()
    for rt in raw_types:
        cats.update(mapping.get(rt, ["curated-interaction"]))
    return sorted(cats)


def graph_stats(G, label: str) -> dict:
    n = G.number_of_nodes()
    e = G.number_of_edges()
    iso = sum(1 for v in G if G.degree(v) == 0)
    Gu = G.to_undirected() if G.is_directed() else G
    ccs = list(nx.connected_components(Gu))
    lcc = max(ccs, key=len) if ccs else set()
    return dict(label=label, nodes=n, edges=e, isolates=iso,
                isolate_frac=round(iso/n, 4) if n else 0,
                density=round(nx.density(G), 6),
                components=len(ccs), lcc_size=len(lcc),
                lcc_frac=round(len(lcc)/n, 4) if n else 0)


# ── Reactome ─────────────────────────────────────────────────────────

def build_reactome(universe: set):
    """
    Reactome edges via ContentService interactors/static endpoint.
    Two genes get an edge if they co-participate in a reaction / complex.
    """
    log.info("═" * 55)
    log.info("REACTOME  (%d genes)", len(universe))
    log.info("═" * 55)

    base = "https://reactome.org/ContentService"
    edges = defaultdict(lambda: dict(w=0, types=set()))
    hit = 0

    for i, gene in enumerate(sorted(universe), 1):
        if i % 25 == 0:
            log.info("  reactome %d / %d …", i, len(universe))
        try:
            r = requests.get(
                f"{base}/interactors/static/molecule/{gene}/details",
                params={"page": 1, "pageSize": 500},
                headers={"Accept": "application/json"}, timeout=30)
            if r.status_code != 200:
                continue
            data = r.json()
            for ent in data.get("entities", []):
                for ix in ent.get("interactors", []):
                    partner = ix.get("alias", "")
                    if partner in universe and partner != gene:
                        key = tuple(sorted([gene, partner]))
                        edges[key]["w"] += max(ix.get("score", 0), 1)
                        edges[key]["types"].add("reaction")
            hit += 1
            time.sleep(0.08)
        except requests.RequestException:
            continue

    log.info("Reactome: %d genes returned data, %d edges", hit, len(edges))

    G = nx.Graph()
    G.add_nodes_from(sorted(universe))
    records = []
    for (a, b), d in edges.items():
        G.add_edge(a, b, weight=d["w"])
        h = harmonise(list(d["types"]),
                      {"reaction": ["curated-interaction"],
                       "complex":  ["curated-interaction"],
                       "default":  ["curated-interaction"]})
        records.append(dict(source=a, target=b, database="Reactome",
                            weight=d["w"],
                            raw_types=";".join(d["types"]),
                            harmonised=";".join(h), directed=False))
    _log_graph(G, "Reactome")
    return G, records


# ── KEGG ─────────────────────────────────────────────────────────────

def _kegg_entrez_to_symbol(entrez_ids: set) -> dict:
    """Map Entrez IDs → HGNC symbols via mygene (batch)."""
    import mygene
    mg = mygene.MyGeneInfo()
    out = mg.querymany(list(entrez_ids), scopes="entrezgene",
                       fields="symbol", species="human", returnall=True)
    m = {}
    for h in out["out"]:
        if "symbol" in h and not h.get("notfound"):
            m[str(h["query"])] = h["symbol"]
    log.info("  mygene mapped %d / %d Entrez → symbol", len(m), len(entrez_ids))
    return m


def build_kegg(universe: set, pathway: str = "hsa04151"):
    """
    KEGG edges from KGML.  Preserves native directionality.
    Returns directed graph, undirected projection, edge records.
    """
    log.info("═" * 55)
    log.info("KEGG  (%d genes, pathway %s)", len(universe), pathway)
    log.info("═" * 55)

    # 1. fetch KGML
    log.info("Fetching KGML …")
    r = requests.get(f"https://rest.kegg.jp/get/{pathway}/kgml", timeout=60)
    r.raise_for_status()
    root = ET.fromstring(r.text)
    log.info("KGML: %s", root.attrib.get("title", pathway))

    # 2. collect Entrez IDs from gene entries
    entry_ids = {}          # xml-id → list of "hsa:XXXX"
    all_entrez = set()
    for ent in root.findall("entry"):
        if ent.attrib.get("type") != "gene":
            continue
        names = ent.attrib.get("name", "").split()
        entry_ids[ent.attrib["id"]] = names
        for n in names:
            if n.startswith("hsa:"):
                all_entrez.add(n.replace("hsa:", ""))

    log.info("KGML entries: %d gene groups, %d unique Entrez IDs",
             len(entry_ids), len(all_entrez))

    # 3. try graphics name first (fast, no API), fall back to mygene
    gfx_map = {}            # "hsa:XXXX" → symbol
    for ent in root.findall("entry"):
        if ent.attrib.get("type") != "gene":
            continue
        gfx = ent.find("graphics")
        if gfx is None:
            continue
        label = gfx.attrib.get("name", "")
        symbols = [s.strip().rstrip(",") for s in label.split(",")]
        symbols = [s.split("...")[0].strip() for s in symbols]
        hsa_names = ent.attrib.get("name", "").split()
        for hsa, sym in zip(hsa_names, symbols):
            if sym and re.match(r'^[A-Z][A-Z0-9]+$', sym):
                gfx_map[hsa] = sym

    # fill gaps via mygene
    still_need = {eid for eid in all_entrez if f"hsa:{eid}" not in gfx_map}
    mg_map = {}
    if still_need:
        log.info("  %d IDs not in graphics labels, using mygene …", len(still_need))
        mg_map = _kegg_entrez_to_symbol(still_need)

    # merge
    id2sym = {}
    for eid in all_entrez:
        hsa = f"hsa:{eid}"
        if hsa in gfx_map:
            id2sym[hsa] = gfx_map[hsa]
        elif eid in mg_map:
            id2sym[hsa] = mg_map[eid]

    log.info("Symbol mapping: %d / %d Entrez resolved", len(id2sym), len(all_entrez))

    # 4. map xml entry ids → universe gene sets
    entry2genes = {}
    for eid, hsa_list in entry_ids.items():
        genes = {id2sym[h] for h in hsa_list if h in id2sym and id2sym[h] in universe}
        if genes:
            entry2genes[eid] = genes

    # 5. parse <relation> elements
    edge_data = defaultdict(lambda: dict(rtypes=set(), subtypes=set()))
    n_rel = 0
    for rel in root.findall("relation"):
        e1, e2 = rel.attrib.get("entry1"), rel.attrib.get("entry2")
        rtype = rel.attrib.get("type", "")
        if e1 not in entry2genes or e2 not in entry2genes:
            continue
        subs = {s.attrib.get("name", "") for s in rel.findall("subtype")}
        for g1 in entry2genes[e1]:
            for g2 in entry2genes[e2]:
                if g1 != g2:
                    edge_data[(g1, g2)]["rtypes"].add(rtype)
                    edge_data[(g1, g2)]["subtypes"].update(subs)
                    n_rel += 1

    log.info("KGML relations → %d directed gene-pair edges", len(edge_data))

    # 6. build graphs
    Gd = nx.DiGraph();  Gd.add_nodes_from(sorted(universe))
    Gu = nx.Graph();    Gu.add_nodes_from(sorted(universe))
    records = []

    for (a, b), d in edge_data.items():
        rt = sorted(d["rtypes"])
        h  = harmonise(rt, KEGG_MAP)
        Gd.add_edge(a, b)
        Gu.add_edge(a, b)
        records.append(dict(source=a, target=b, database="KEGG",
                            weight=1, raw_types=";".join(rt),
                            subtypes=";".join(sorted(d["subtypes"])),
                            harmonised=";".join(h), directed=True))

    _log_graph(Gd, "KEGG directed")
    _log_graph(Gu, "KEGG undirected")
    return Gd, Gu, records


# ── STRING ───────────────────────────────────────────────────────────

def build_string(universe: set, species: int = 9606,
                 thr_lo: float = 0.400, thr_hi: float = 0.700):
    """
    STRING edges via API v12.0.
    Dual thresholds applied as co-equal analysis arms.
    Per-channel subscores recorded.
    """
    log.info("═" * 55)
    log.info("STRING  (%d genes, species %d, thresholds %.3f / %.3f)",
             len(universe), species, thr_lo, thr_hi)
    log.info("═" * 55)

    genes = sorted(universe)

    # 1. map symbols → STRING IDs
    log.info("Mapping symbols → STRING IDs …")
    sid = {}
    for i in range(0, len(genes), STRING_BATCH):
        batch = genes[i:i+STRING_BATCH]
        try:
            r = requests.post("https://string-db.org/api/json/get_string_ids",
                              data={"identifiers": "\r".join(batch),
                                    "species": species, "limit": 1,
                                    "caller_identity": "cancer_net_sens"},
                              timeout=120)
            r.raise_for_status()
            for e in r.json():
                q = e.get("queryItem", "")
                if q in universe and e.get("stringId"):
                    sid[q] = e["stringId"]
        except requests.RequestException as exc:
            log.warning("  STRING ID batch failed: %s", exc)
        time.sleep(1)

    log.info("STRING: %d / %d mapped", len(sid), len(universe))

    # 2. fetch network
    log.info("Fetching interactions …")
    raw = []
    ids = list(sid.values())
    for i in range(0, len(ids), STRING_BATCH):
        batch = ids[i:i+STRING_BATCH]
        try:
            r = requests.post("https://string-db.org/api/json/network",
                              data={"identifiers": "\r".join(batch),
                                    "species": species,
                                    "caller_identity": "cancer_net_sens",
                                    "network_type": "functional"},
                              timeout=300)
            r.raise_for_status()
            raw.extend(r.json())
            log.info("  batch %d: %d interactions", i//STRING_BATCH+1, len(r.json()))
        except requests.RequestException as exc:
            log.warning("  STRING network batch failed: %s", exc)
        time.sleep(1)

    log.info("STRING: %d raw interactions total", len(raw))

    # reverse map
    rev = {v: k for k, v in sid.items()}

    # 3. build dual-threshold graphs
    Glo = nx.Graph(); Glo.add_nodes_from(sorted(universe))
    Ghi = nx.Graph(); Ghi.add_nodes_from(sorted(universe))
    records = []
    seen = set()

    for ix in raw:
        g1 = ix.get("preferredName_A", "")
        g2 = ix.get("preferredName_B", "")
        if g1 not in universe:
            g1 = rev.get(ix.get("stringId_A", ""), g1)
        if g2 not in universe:
            g2 = rev.get(ix.get("stringId_B", ""), g2)
        if g1 not in universe or g2 not in universe or g1 == g2:
            continue
        key = tuple(sorted([g1, g2]))
        if key in seen:
            continue
        seen.add(key)

        score = ix.get("score", 0)

        # per-channel scores
        channels = {}
        for ch in STRING_MAP:
            v = ix.get(ch, 0)
            if v:
                channels[ch] = v

        active = [c for c, v in channels.items() if v > 0]
        h = harmonise(active, STRING_MAP) if active else ["curated-interaction"]

        if score >= thr_lo:
            Glo.add_edge(g1, g2, score=score)
            records.append(dict(
                source=g1, target=g2, database="STRING",
                weight=score, combined_score=score,
                raw_types=";".join(active) or "combined",
                harmonised=";".join(h), directed=False,
                above_400=True, above_700=score >= thr_hi,
                **{f"ch_{c}": v for c, v in channels.items()}))
        if score >= thr_hi:
            Ghi.add_edge(g1, g2, score=score)

    _log_graph(Glo, f"STRING ≥{thr_lo}")
    _log_graph(Ghi, f"STRING ≥{thr_hi}")
    return Glo, Ghi, records


# ── output ───────────────────────────────────────────────────────────

def _log_graph(G, label):
    iso = sum(1 for v in G if G.degree(v) == 0)
    log.info("  %s → %d nodes, %d edges, %d isolates (%.0f%%)",
             label, G.number_of_nodes(), G.number_of_edges(),
             iso, 100*iso/max(G.number_of_nodes(), 1))


def save_edges(G, path, directed=False):
    rows = []
    for u, v, d in G.edges(data=True):
        row = {"source": u, "target": v}
        for k, val in d.items():
            if isinstance(val, (int, float, str, bool)):
                row[k] = val
        rows.append(row)
    pd.DataFrame(rows).to_csv(path, index=False)
    return len(rows)


def save_graphml(G, path):
    H = G.copy()
    for _, _, d in H.edges(data=True):
        for k in list(d):
            if isinstance(d[k], (set, list)):
                d[k] = ";".join(str(x) for x in d[k])
    nx.write_graphml(H, str(path))


# ── main ─────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description="Step 2: Network Reconstruction")
    ap.add_argument("--universe", required=True, help="Gene-universe .txt from Step 1")
    ap.add_argument("--name",     required=True, help="Short slug (hallmark_pi3k / kegg_hsa04151 / hallmark_dna_repair)")
    ap.add_argument("--outdir",   default="./results/step2")
    ap.add_argument("--kegg-pathway", default="hsa04151")
    ap.add_argument("--string-species", type=int, default=9606)
    ap.add_argument("--skip-reactome", action="store_true")
    ap.add_argument("--skip-kegg",     action="store_true")
    ap.add_argument("--skip-string",   action="store_true")
    args = ap.parse_args()

    out = Path(args.outdir) / args.name
    out.mkdir(parents=True, exist_ok=True)
    log.info("Output → %s", out.resolve())

    universe = load_universe(args.universe)
    all_records = []
    stats = []
    graphs = {}

    # ── Reactome ──
    if not args.skip_reactome:
        try:
            G, rec = build_reactome(universe)
            graphs["reactome"] = G
            all_records += rec
            stats.append(graph_stats(G, "Reactome"))
            save_edges(G, out / "edges_reactome.csv")
            save_graphml(G, out / "network_reactome.graphml")
        except Exception as e:
            log.error("Reactome FAILED: %s  (re-run with --skip-reactome)", e)
    else:
        log.info("Skipping Reactome")

    # ── KEGG ──
    if not args.skip_kegg:
        try:
            Gd, Gu, rec = build_kegg(universe, args.kegg_pathway)
            graphs["kegg_dir"] = Gd
            graphs["kegg_undir"] = Gu
            all_records += rec
            stats.append(graph_stats(Gd, "KEGG (directed)"))
            stats.append(graph_stats(Gu, "KEGG (undirected)"))
            save_edges(Gd, out / "edges_kegg_directed.csv", directed=True)
            save_edges(Gu, out / "edges_kegg_undirected.csv")
            save_graphml(Gd, out / "network_kegg_directed.graphml")
            save_graphml(Gu, out / "network_kegg_undirected.graphml")
        except Exception as e:
            log.error("KEGG FAILED: %s  (re-run with --skip-kegg)", e)
    else:
        log.info("Skipping KEGG")

    # ── STRING ──
    if not args.skip_string:
        try:
            Glo, Ghi, rec = build_string(universe, args.string_species)
            graphs["string_400"] = Glo
            graphs["string_700"] = Ghi
            all_records += rec
            stats.append(graph_stats(Glo, "STRING ≥0.400"))
            stats.append(graph_stats(Ghi, "STRING ≥0.700"))
            save_edges(Glo, out / "edges_string_400.csv")
            save_edges(Ghi, out / "edges_string_700.csv")
            save_graphml(Glo, out / "network_string_400.graphml")
            save_graphml(Ghi, out / "network_string_700.graphml")
        except Exception as e:
            log.error("STRING FAILED: %s  (re-run with --skip-string)", e)
    else:
        log.info("Skipping STRING")

    # ── edge-type composition audit ──
    if all_records:
        df = pd.DataFrame(all_records)
        df.to_csv(out / "edges_all_annotated.csv", index=False)

        comp = []
        for db in df["database"].unique():
            sub = df[df["database"] == db]
            total = len(sub)
            for cat in HARMONISED:
                n = sub["harmonised"].str.contains(cat, na=False).sum()
                comp.append(dict(database=db, category=cat,
                                 count=int(n), fraction=round(n/total, 4) if total else 0))
            comp.append(dict(database=db, category="TOTAL",
                             count=total, fraction=1.0))
        pd.DataFrame(comp).to_csv(out / "edge_type_composition.csv", index=False)

    # ── summary ──
    if stats:
        pd.DataFrame(stats).to_csv(out / "network_summary_stats.csv", index=False)
        log.info("\n%s", "-" * 70)
        log.info("SUMMARY  (%s)", args.name)
        log.info("-" * 70)
        for s in stats:
            log.info("  %-22s  %4d nodes  %5d edges  %4d isolates (%4.1f%%)  LCC %d (%.0f%%)",
                     s["label"], s["nodes"], s["edges"], s["isolates"],
                     s["isolate_frac"]*100, s["lcc_size"], s["lcc_frac"]*100)

    summary = dict(
        step="02_network_reconstruction",
        timestamp=datetime.now(timezone.utc).isoformat(),
        universe=dict(name=args.name, file=str(args.universe), n=len(universe)),
        params=dict(kegg=args.kegg_pathway, species=args.string_species,
                    string_lo=0.400, string_hi=0.700),
        skipped=dict(reactome=args.skip_reactome, kegg=args.skip_kegg,
                     string=args.skip_string),
        stats=stats,
        harmonised_categories=HARMONISED,
        files=[f.name for f in out.iterdir() if f.is_file()],
    )
    (out / "step2_summary.json").write_text(json.dumps(summary, indent=2))

    log.info("\n✓  Step 2 complete → %s", out.resolve())
    return 0


if __name__ == "__main__":
    sys.exit(main())
