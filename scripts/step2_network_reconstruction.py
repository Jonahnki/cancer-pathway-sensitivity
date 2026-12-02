#!/usr/bin/env python3
"""
Step 2: Per-Database Network Reconstruction
=============================================
Cross-Resource Sensitivity Analysis Pipeline — Step 2 of 10

Reconstructs three independent networks per gene universe, one per database
(Reactome, KEGG, STRING), holding the fixed node set identical across all
three and allowing only edges to vary.

Databases and edge extraction:
  - Reactome: reaction/complex co-participation via ContentService REST API
  - KEGG:     PPrel/ECrel/GErel/PCrel from KGML via KEGG REST API
  - STRING:   combined_score at dual thresholds (0.400 and 0.700) via STRING API v12.0

Edge-type harmonisation into 5 categories:
  1. curated-interaction
  2. metabolic-linkage
  3. regulatory
  4. expression-association
  5. literature-derived

KEGG directed/undirected dual treatment:
  - KEGG edges are natively directed; preserved as such
  - Undirected projection also produced for cross-database comparisons

Usage:
  python step2_network_reconstruction.py \\
      --gene-universe ./results/step1/gene_universe_hallmark_pi3k_akt_mtor.txt \\
      --universe-name hallmark_pi3k \\
      --outdir ./results/step2 \\
      --string-species 9606

Requires:
  pip install pandas requests networkx
  (optional for KGML parsing from R: rpy2, KEGGgraph via Bioconductor)

Notes:
  - STRING API accepts max 2000 proteins per request; queries are batched.
  - KEGG REST API has rate limits (max ~10 requests/sec); script respects this.
  - Reactome ContentService can be slow for large pathways; timeouts are generous.
  - All outputs are deterministic given the same API responses.
"""

import argparse
import json
import logging
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path

import networkx as nx
import pandas as pd

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger("step2")


# ===================================================================
# CONSTANTS
# ===================================================================

# Harmonised edge-evidence categories (proposal Section 3)
HARMONISED_CATEGORIES = [
    "curated-interaction",
    "metabolic-linkage",
    "regulatory",
    "expression-association",
    "literature-derived",
]

# Mapping: Reactome evidence → harmonised categories
# Reactome edges are co-participation (reaction/complex), so primarily curated-interaction.
# If Reactome tags an event as "regulation", it also gets regulatory.
REACTOME_TYPE_MAP = {
    "reaction": ["curated-interaction"],
    "complex": ["curated-interaction"],
    "regulation": ["curated-interaction", "regulatory"],
    "catalysis": ["curated-interaction", "metabolic-linkage"],
    "default": ["curated-interaction"],
}

# Mapping: KEGG relation types → harmonised categories
KEGG_TYPE_MAP = {
    "PPrel": ["curated-interaction"],
    "ECrel": ["metabolic-linkage"],
    "GErel": ["regulatory"],
    "PCrel": ["metabolic-linkage"],
}

# Mapping: STRING evidence channels → harmonised categories
STRING_CHANNEL_MAP = {
    "neighborhood": ["curated-interaction"],
    "neighborhood_transferred": ["curated-interaction"],
    "fusion": ["curated-interaction"],
    "cooccurence": ["metabolic-linkage"],    # STRING uses this spelling
    "coexpression": ["expression-association"],
    "coexpression_transferred": ["expression-association"],
    "experiments": ["curated-interaction"],
    "experiments_transferred": ["curated-interaction"],
    "database": ["curated-interaction"],
    "database_transferred": ["curated-interaction"],
    "textmining": ["literature-derived"],
    "textmining_transferred": ["literature-derived"],
    "combined_score": [],  # aggregate, not a channel
}

# STRING API config
STRING_API_BASE = "https://string-db.org/api"
STRING_API_VERSION = "12.0"
STRING_MAX_BATCH = 2000

# KEGG REST config
KEGG_REST_BASE = "https://rest.kegg.jp"
KEGG_REQUEST_DELAY = 0.15  # seconds between requests (respect rate limit)


# ===================================================================
# UTILITY
# ===================================================================

def load_gene_universe(path: str) -> set:
    """Load a gene-universe file (one gene per line)."""
    genes = set()
    with open(path) as f:
        for line in f:
            g = line.strip()
            if g and not g.startswith("#"):
                genes.add(g)
    log.info("Loaded gene universe: %d genes from %s", len(genes), path)
    return genes


def harmonise_edge_categories(raw_types: list, type_map: dict) -> list:
    """Map raw edge types to harmonised categories via a type map."""
    cats = set()
    for rt in raw_types:
        mapped = type_map.get(rt, type_map.get("default", []))
        cats.update(mapped)
    return sorted(cats)


# ===================================================================
# REACTOME NETWORK EXTRACTION
# ===================================================================

def build_reactome_network(gene_universe: set) -> tuple:
    """
    Extract Reactome edges via the ContentService REST API.

    Strategy:
      1. For each gene, query ContentService for interactors within Reactome
      2. Keep only edges where both endpoints are in the gene universe
      3. Record co-participation count as edge weight

    Returns: (nx.Graph, list of edge dicts)
    """
    import requests

    log.info("=" * 50)
    log.info("REACTOME: Building network for %d genes", len(gene_universe))
    log.info("=" * 50)

    # Approach: Use Reactome's pathway participants and interactors endpoints.
    # For each gene, find all Reactome entities referencing it, then find
    # co-participants in shared reactions/complexes.

    edges = defaultdict(lambda: {"weight": 0, "reaction_types": set()})
    genes_queried = 0
    genes_with_data = 0

    for gene in sorted(gene_universe):
        genes_queried += 1
        if genes_queried % 20 == 0:
            log.info("  Reactome: queried %d / %d genes...", genes_queried, len(gene_universe))

        # Search for the gene in Reactome
        try:
            search_url = (
                f"https://reactome.org/ContentService/search/query"
                f"?query={gene}&species=Homo+sapiens&types=Protein"
            )
            resp = requests.get(search_url, timeout=30, headers={"Accept": "application/json"})
            if resp.status_code != 200:
                continue

            data = resp.json()
            entries = data.get("results", [])
            if not entries:
                continue

            genes_with_data += 1

            # Get interactors for this gene
            interactors_url = (
                f"https://reactome.org/ContentService/interactors/static/molecule"
                f"/{gene}/details?page=1&pageSize=1000"
            )
            resp2 = requests.get(interactors_url, timeout=30, headers={"Accept": "application/json"})
            if resp2.status_code != 200:
                continue

            idata = resp2.json()
            entities = idata.get("entities", [])
            for entity in entities:
                interactors_list = entity.get("interactors", [])
                for interactor in interactors_list:
                    partner = interactor.get("alias", "")
                    # Check aliases and accession
                    partner_genes = set()
                    if partner and partner in gene_universe:
                        partner_genes.add(partner)
                    # Also check accession-based mapping
                    acc = interactor.get("acc", "")
                    if acc in gene_universe:
                        partner_genes.add(acc)

                    for pg in partner_genes:
                        if pg != gene:
                            key = tuple(sorted([gene, pg]))
                            edges[key]["weight"] += interactor.get("score", 1)
                            edges[key]["reaction_types"].add("reaction")

            time.sleep(0.1)  # Rate limiting

        except requests.exceptions.RequestException as e:
            log.warning("  Reactome request failed for %s: %s", gene, e)
            continue

    log.info("Reactome: %d genes had data, %d edges found", genes_with_data, len(edges))

    # Build the graph
    G = nx.Graph()
    G.add_nodes_from(sorted(gene_universe))

    edge_records = []
    for (g1, g2), edata in edges.items():
        G.add_edge(g1, g2, weight=edata["weight"])
        raw_types = list(edata["reaction_types"])
        harmonised = harmonise_edge_categories(raw_types, REACTOME_TYPE_MAP)
        edge_records.append({
            "source": g1,
            "target": g2,
            "database": "Reactome",
            "weight": edata["weight"],
            "raw_edge_types": ";".join(raw_types),
            "harmonised_categories": ";".join(harmonised),
            "directed": False,
        })

    log.info("Reactome graph: %d nodes, %d edges, %d isolates",
             G.number_of_nodes(), G.number_of_edges(),
             sum(1 for n in G.nodes() if G.degree(n) == 0))

    return G, edge_records


# ===================================================================
# KEGG NETWORK EXTRACTION
# ===================================================================

def build_kegg_network(gene_universe: set, pathway_id: str = "hsa04151") -> tuple:
    """
    Extract KEGG edges from KGML (KEGG Markup Language).

    Strategy:
      1. Download KGML for the pathway via KEGG REST API
      2. Parse relation elements (PPrel, ECrel, GErel, PCrel)
      3. Map KEGG gene IDs to HGNC symbols
      4. Keep only edges where both endpoints are in the gene universe
      5. Preserve directionality (KEGG edges are natively directed)

    Returns: (nx.DiGraph, nx.Graph [undirected projection], list of edge dicts)
    """
    import requests
    import xml.etree.ElementTree as ET

    log.info("=" * 50)
    log.info("KEGG: Building network for %d genes (pathway %s)", len(gene_universe), pathway_id)
    log.info("=" * 50)

    # Step 1: Get KGML
    kgml_url = f"{KEGG_REST_BASE}/get/{pathway_id}/kgml"
    log.info("Fetching KGML from %s", kgml_url)
    resp = requests.get(kgml_url, timeout=60)
    resp.raise_for_status()
    kgml_text = resp.text

    root = ET.fromstring(kgml_text)
    log.info("KGML parsed: pathway=%s", root.attrib.get("title", pathway_id))

    # Step 2: Build KEGG entry ID → gene symbol mapping
    # KEGG entries have an 'id' attribute (internal) and 'name' attribute (e.g., "hsa:7157")
    entry_to_genes = {}  # entry_id → set of HGNC symbols
    kegg_id_to_symbol = {}  # We'll need to map hsa:XXXXX to symbols

    # First, collect all Entrez IDs from entries
    all_entrez = set()
    entry_names = {}  # entry_id → list of "hsa:XXXX" strings
    for entry in root.findall("entry"):
        eid = entry.attrib["id"]
        etype = entry.attrib.get("type", "")
        if etype != "gene":
            continue
        names = entry.attrib.get("name", "").split()
        entry_names[eid] = names
        for n in names:
            if n.startswith("hsa:"):
                all_entrez.add(n.replace("hsa:", ""))

    log.info("KGML: %d gene entries, %d unique Entrez IDs", len(entry_names), len(all_entrez))

    # Map Entrez → HGNC symbol via KEGG REST (conv endpoint)
    # Batch in groups of 10 genes
    entrez_list = sorted(all_entrez)
    for i in range(0, len(entrez_list), 10):
        batch = entrez_list[i:i+10]
        query = "+".join(f"hsa:{eid}" for eid in batch)
        conv_url = f"{KEGG_REST_BASE}/conv/genes/ncbi-geneid:{'+'.join(batch)}"

        # Alternative: use the /get endpoint to find gene symbols
        for eid in batch:
            try:
                gene_url = f"{KEGG_REST_BASE}/get/hsa:{eid}"
                resp = requests.get(gene_url, timeout=30)
                if resp.status_code == 200:
                    # Parse the SYMBOL from the flat file
                    for line in resp.text.split("\n"):
                        if line.startswith("SYMBOL"):
                            symbol = line.split(None, 1)[1].strip().split(",")[0].strip()
                            kegg_id_to_symbol[f"hsa:{eid}"] = symbol
                            break
                time.sleep(KEGG_REQUEST_DELAY)
            except requests.exceptions.RequestException:
                continue

        if (i + 10) % 100 == 0:
            log.info("  KEGG symbol lookup: %d / %d", min(i + 10, len(entrez_list)), len(entrez_list))

    log.info("KEGG: mapped %d / %d Entrez IDs to symbols", len(kegg_id_to_symbol), len(all_entrez))

    # Build entry_id → gene symbols mapping
    for eid, names in entry_names.items():
        symbols = set()
        for n in names:
            if n in kegg_id_to_symbol:
                s = kegg_id_to_symbol[n]
                if s in gene_universe:
                    symbols.add(s)
        if symbols:
            entry_to_genes[eid] = symbols

    # Step 3: Parse relations
    edges = defaultdict(lambda: {"relation_types": set(), "subtypes": set()})
    relations_parsed = 0
    relations_in_universe = 0

    for relation in root.findall("relation"):
        entry1 = relation.attrib.get("entry1", "")
        entry2 = relation.attrib.get("entry2", "")
        rtype = relation.attrib.get("type", "")
        relations_parsed += 1

        if entry1 not in entry_to_genes or entry2 not in entry_to_genes:
            continue

        # Collect subtypes (e.g., activation, inhibition, phosphorylation)
        subtypes = set()
        for subtype in relation.findall("subtype"):
            subtypes.add(subtype.attrib.get("name", ""))

        # Create edges between all gene pairs from the two entries
        for g1 in entry_to_genes[entry1]:
            for g2 in entry_to_genes[entry2]:
                if g1 != g2:
                    # Directed: g1 → g2 (preserve KEGG directionality)
                    edges[(g1, g2)]["relation_types"].add(rtype)
                    edges[(g1, g2)]["subtypes"].update(subtypes)
                    relations_in_universe += 1

    log.info("KGML: %d relations parsed, %d involving universe genes",
             relations_parsed, relations_in_universe)
    log.info("KEGG: %d directed edges (unique gene pairs)", len(edges))

    # Build directed graph
    G_dir = nx.DiGraph()
    G_dir.add_nodes_from(sorted(gene_universe))

    # Build undirected projection
    G_undir = nx.Graph()
    G_undir.add_nodes_from(sorted(gene_universe))

    edge_records = []
    for (g1, g2), edata in edges.items():
        raw_types = sorted(edata["relation_types"])
        harmonised = set()
        for rt in raw_types:
            harmonised.update(KEGG_TYPE_MAP.get(rt, ["curated-interaction"]))
        harmonised = sorted(harmonised)

        G_dir.add_edge(g1, g2, relation_types=raw_types, subtypes=list(edata["subtypes"]))
        G_undir.add_edge(g1, g2, relation_types=raw_types, subtypes=list(edata["subtypes"]))

        edge_records.append({
            "source": g1,
            "target": g2,
            "database": "KEGG",
            "weight": 1,
            "raw_edge_types": ";".join(raw_types),
            "raw_subtypes": ";".join(sorted(edata["subtypes"])),
            "harmonised_categories": ";".join(harmonised),
            "directed": True,
        })

    log.info("KEGG directed graph: %d nodes, %d edges, %d isolates",
             G_dir.number_of_nodes(), G_dir.number_of_edges(),
             sum(1 for n in G_dir.nodes() if G_dir.degree(n) == 0))
    log.info("KEGG undirected projection: %d nodes, %d edges, %d isolates",
             G_undir.number_of_nodes(), G_undir.number_of_edges(),
             sum(1 for n in G_undir.nodes() if G_undir.degree(n) == 0))

    return G_dir, G_undir, edge_records


# ===================================================================
# STRING NETWORK EXTRACTION
# ===================================================================

def build_string_network(
    gene_universe: set,
    species: int = 9606,
    threshold_low: float = 0.400,
    threshold_high: float = 0.700,
) -> tuple:
    """
    Extract STRING edges via the STRING API v12.0.

    Strategy:
      1. Map gene symbols to STRING identifiers
      2. Query the network endpoint for all pairwise interactions
      3. Apply dual confidence thresholds (0.400 and 0.700)
      4. Record all evidence-channel subscores per edge

    Returns: (nx.Graph at 0.400, nx.Graph at 0.700, list of edge dicts)
    """
    import requests

    log.info("=" * 50)
    log.info("STRING: Building network for %d genes (species %d)", len(gene_universe), species)
    log.info("=" * 50)

    # Step 1: Map gene symbols to STRING identifiers
    log.info("Mapping gene symbols to STRING identifiers...")
    genes_list = sorted(gene_universe)
    string_ids = {}  # gene_symbol → string_id
    unmapped = []

    # Batch mapping (STRING accepts up to 2000 per request)
    for i in range(0, len(genes_list), STRING_MAX_BATCH):
        batch = genes_list[i:i + STRING_MAX_BATCH]
        try:
            resp = requests.post(
                f"{STRING_API_BASE}/json/get_string_ids",
                data={
                    "identifiers": "\r".join(batch),
                    "species": species,
                    "limit": 1,
                    "caller_identity": "cancer_pathway_sensitivity_analysis",
                },
                timeout=120,
            )
            resp.raise_for_status()
            data = resp.json()

            for entry in data:
                query_name = entry.get("queryItem", "")
                preferred = entry.get("preferredName", "")
                string_id = entry.get("stringId", "")
                if string_id and query_name in gene_universe:
                    string_ids[query_name] = string_id

        except requests.exceptions.RequestException as e:
            log.warning("STRING ID mapping batch failed: %s", e)
            unmapped.extend(batch)
        time.sleep(1)  # Rate limiting

    mapped = set(string_ids.keys())
    unmapped = gene_universe - mapped
    log.info("STRING: %d / %d genes mapped to STRING IDs, %d unmapped",
             len(mapped), len(gene_universe), len(unmapped))
    if unmapped and len(unmapped) <= 20:
        log.info("  Unmapped: %s", sorted(unmapped))

    # Step 2: Query network interactions
    log.info("Fetching STRING interactions...")
    all_interactions = []
    string_id_list = list(string_ids.values())

    for i in range(0, len(string_id_list), STRING_MAX_BATCH):
        batch = string_id_list[i:i + STRING_MAX_BATCH]
        try:
            resp = requests.post(
                f"{STRING_API_BASE}/json/network",
                data={
                    "identifiers": "\r".join(batch),
                    "species": species,
                    "caller_identity": "cancer_pathway_sensitivity_analysis",
                    "network_type": "functional",
                },
                timeout=300,
            )
            resp.raise_for_status()
            data = resp.json()
            all_interactions.extend(data)
            log.info("  STRING batch %d: %d interactions returned",
                     i // STRING_MAX_BATCH + 1, len(data))

        except requests.exceptions.RequestException as e:
            log.warning("STRING network batch failed: %s", e)
        time.sleep(1)

    log.info("STRING: %d total raw interactions retrieved", len(all_interactions))

    # Build reverse mapping: string_id → gene_symbol
    id_to_gene = {v: k for k, v in string_ids.items()}

    # Step 3: Process interactions and build graphs at dual thresholds
    G_low = nx.Graph()
    G_low.add_nodes_from(sorted(gene_universe))
    G_high = nx.Graph()
    G_high.add_nodes_from(sorted(gene_universe))

    edge_records = []
    seen_edges = set()

    for interaction in all_interactions:
        # STRING returns preferredName fields
        g1 = interaction.get("preferredName_A", "")
        g2 = interaction.get("preferredName_B", "")

        # Also try string IDs if preferredName doesn't match
        if g1 not in gene_universe:
            sid = interaction.get("stringId_A", "")
            g1 = id_to_gene.get(sid, g1)
        if g2 not in gene_universe:
            sid = interaction.get("stringId_B", "")
            g2 = id_to_gene.get(sid, g2)

        if g1 not in gene_universe or g2 not in gene_universe:
            continue
        if g1 == g2:
            continue

        edge_key = tuple(sorted([g1, g2]))
        if edge_key in seen_edges:
            continue
        seen_edges.add(edge_key)

        score = interaction.get("score", 0)

        # Extract per-channel subscores
        channels = {}
        for ch_name in STRING_CHANNEL_MAP:
            if ch_name == "combined_score":
                continue
            val = interaction.get(f"nscore" if ch_name == "neighborhood" else ch_name, 0)
            # STRING API returns these as named fields
            ch_score = interaction.get(ch_name, 0)
            if ch_score:
                channels[ch_name] = ch_score

        # Determine harmonised categories from active channels
        raw_types = [ch for ch, s in channels.items() if s and s > 0]
        harmonised = set()
        for rt in raw_types:
            harmonised.update(STRING_CHANNEL_MAP.get(rt, []))
        if not harmonised and score > 0:
            harmonised.add("curated-interaction")
        harmonised = sorted(harmonised)

        # Apply to both thresholds
        if score >= threshold_low:
            G_low.add_edge(g1, g2, score=score, **channels)
        if score >= threshold_high:
            G_high.add_edge(g1, g2, score=score, **channels)

        # Record all edges at minimum threshold
        if score >= threshold_low:
            edge_records.append({
                "source": g1,
                "target": g2,
                "database": "STRING",
                "weight": score,
                "combined_score": score,
                "raw_edge_types": ";".join(raw_types) if raw_types else "combined",
                "harmonised_categories": ";".join(harmonised),
                "directed": False,
                "passes_threshold_400": score >= threshold_low,
                "passes_threshold_700": score >= threshold_high,
                **{f"channel_{k}": v for k, v in channels.items()},
            })

    log.info("STRING (≥%.3f): %d nodes, %d edges, %d isolates",
             threshold_low, G_low.number_of_nodes(), G_low.number_of_edges(),
             sum(1 for n in G_low.nodes() if G_low.degree(n) == 0))
    log.info("STRING (≥%.3f): %d nodes, %d edges, %d isolates",
             threshold_high, G_high.number_of_nodes(), G_high.number_of_edges(),
             sum(1 for n in G_high.nodes() if G_high.degree(n) == 0))

    return G_low, G_high, edge_records


# ===================================================================
# OUTPUT HELPERS
# ===================================================================

def save_adjacency(G, path: Path, directed: bool = False):
    """Save a graph as an adjacency list CSV."""
    rows = []
    if directed and isinstance(G, nx.DiGraph):
        for u, v, d in G.edges(data=True):
            rows.append({"source": u, "target": v, **{k: v_ for k, v_ in d.items() if isinstance(v_, (int, float, str, bool))}})
    else:
        for u, v, d in G.edges(data=True):
            rows.append({"source": u, "target": v, **{k: v_ for k, v_ in d.items() if isinstance(v_, (int, float, str, bool))}})
    df = pd.DataFrame(rows)
    df.to_csv(path, index=False)
    return len(rows)


def save_graph_graphml(G, path: Path):
    """Save graph in GraphML format for interoperability."""
    # Clean attributes for GraphML compatibility
    H = G.copy()
    for u, v, d in H.edges(data=True):
        for key in list(d.keys()):
            if isinstance(d[key], (set, list)):
                d[key] = ";".join(str(x) for x in d[key])
    nx.write_graphml(H, str(path))


def compute_basic_stats(G, label: str) -> dict:
    """Compute basic network statistics."""
    n_nodes = G.number_of_nodes()
    n_edges = G.number_of_edges()
    isolates = sum(1 for n in G.nodes() if G.degree(n) == 0)
    density = nx.density(G)

    stats = {
        "label": label,
        "n_nodes": n_nodes,
        "n_edges": n_edges,
        "n_isolates": isolates,
        "isolate_fraction": round(isolates / n_nodes, 4) if n_nodes else 0,
        "density": round(density, 6),
    }

    # Connected components
    if isinstance(G, nx.DiGraph):
        G_undir = G.to_undirected()
        components = list(nx.connected_components(G_undir))
    else:
        components = list(nx.connected_components(G))

    stats["n_components"] = len(components)
    if components:
        lcc = max(components, key=len)
        stats["lcc_size"] = len(lcc)
        stats["lcc_fraction"] = round(len(lcc) / n_nodes, 4) if n_nodes else 0
    else:
        stats["lcc_size"] = 0
        stats["lcc_fraction"] = 0.0

    return stats


# ===================================================================
# MAIN
# ===================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Step 2: Per-Database Network Reconstruction",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--gene-universe", type=str, required=True,
        help="Path to gene-universe file (one gene per line, from Step 1)",
    )
    parser.add_argument(
        "--universe-name", type=str, required=True,
        help="Short slug for this universe (e.g., hallmark_pi3k, kegg_hsa04151, hallmark_dna_repair)",
    )
    parser.add_argument(
        "--outdir", type=str, default="./results/step2",
        help="Output directory (created if needed). Default: ./results/step2",
    )
    parser.add_argument(
        "--kegg-pathway", type=str, default="hsa04151",
        help="KEGG pathway ID for KGML edge extraction. Default: hsa04151",
    )
    parser.add_argument(
        "--string-species", type=int, default=9606,
        help="NCBI taxonomy ID for STRING queries. Default: 9606 (Homo sapiens)",
    )
    parser.add_argument(
        "--string-threshold-low", type=float, default=0.400,
        help="STRING medium confidence threshold. Default: 0.400",
    )
    parser.add_argument(
        "--string-threshold-high", type=float, default=0.700,
        help="STRING high confidence threshold. Default: 0.700",
    )
    parser.add_argument(
        "--skip-reactome", action="store_true",
        help="Skip Reactome (use if ContentService is unreachable)",
    )
    parser.add_argument(
        "--skip-kegg", action="store_true",
        help="Skip KEGG (use if REST API is unreachable)",
    )
    parser.add_argument(
        "--skip-string", action="store_true",
        help="Skip STRING (use if STRING API is unreachable)",
    )
    args = parser.parse_args()

    out_dir = Path(args.outdir) / args.universe_name
    out_dir.mkdir(parents=True, exist_ok=True)
    log.info("Output directory: %s", out_dir.resolve())

    # Load gene universe
    gene_universe = load_gene_universe(args.gene_universe)

    # ------------------------------------------------------------------
    # Network extraction per database
    # ------------------------------------------------------------------
    all_edge_records = []
    network_stats = []
    graphs = {}

    # --- REACTOME ---
    if not args.skip_reactome:
        try:
            G_react, react_edges = build_reactome_network(gene_universe)
            graphs["reactome"] = G_react
            all_edge_records.extend(react_edges)
            network_stats.append(compute_basic_stats(G_react, "Reactome"))

            n = save_adjacency(G_react, out_dir / "edges_reactome.csv")
            save_graph_graphml(G_react, out_dir / "network_reactome.graphml")
            log.info("Reactome: saved %d edges + GraphML", n)
        except Exception as e:
            log.error("Reactome extraction failed: %s", e)
            log.info("Run with --skip-reactome if ContentService is unreachable")
    else:
        log.info("Skipping Reactome (--skip-reactome)")

    # --- KEGG ---
    if not args.skip_kegg:
        try:
            G_kegg_dir, G_kegg_undir, kegg_edges = build_kegg_network(
                gene_universe, args.kegg_pathway,
            )
            graphs["kegg_directed"] = G_kegg_dir
            graphs["kegg_undirected"] = G_kegg_undir
            all_edge_records.extend(kegg_edges)
            network_stats.append(compute_basic_stats(G_kegg_dir, "KEGG (directed)"))
            network_stats.append(compute_basic_stats(G_kegg_undir, "KEGG (undirected)"))

            n = save_adjacency(G_kegg_dir, out_dir / "edges_kegg_directed.csv", directed=True)
            save_adjacency(G_kegg_undir, out_dir / "edges_kegg_undirected.csv")
            save_graph_graphml(G_kegg_dir, out_dir / "network_kegg_directed.graphml")
            save_graph_graphml(G_kegg_undir, out_dir / "network_kegg_undirected.graphml")
            log.info("KEGG: saved %d directed edges + undirected projection + GraphML", n)
        except Exception as e:
            log.error("KEGG extraction failed: %s", e)
            log.info("Run with --skip-kegg if REST API is unreachable")
    else:
        log.info("Skipping KEGG (--skip-kegg)")

    # --- STRING ---
    if not args.skip_string:
        try:
            G_str_low, G_str_high, string_edges = build_string_network(
                gene_universe,
                species=args.string_species,
                threshold_low=args.string_threshold_low,
                threshold_high=args.string_threshold_high,
            )
            graphs["string_400"] = G_str_low
            graphs["string_700"] = G_str_high
            all_edge_records.extend(string_edges)
            network_stats.append(compute_basic_stats(G_str_low, f"STRING (≥{args.string_threshold_low})"))
            network_stats.append(compute_basic_stats(G_str_high, f"STRING (≥{args.string_threshold_high})"))

            save_adjacency(G_str_low, out_dir / "edges_string_400.csv")
            save_adjacency(G_str_high, out_dir / "edges_string_700.csv")
            save_graph_graphml(G_str_low, out_dir / "network_string_400.graphml")
            save_graph_graphml(G_str_high, out_dir / "network_string_700.graphml")
            log.info("STRING: saved edges at both thresholds + GraphML")
        except Exception as e:
            log.error("STRING extraction failed: %s", e)
            log.info("Run with --skip-string if STRING API is unreachable")
    else:
        log.info("Skipping STRING (--skip-string)")

    # ------------------------------------------------------------------
    # Combined edge-type composition audit
    # ------------------------------------------------------------------
    log.info("=" * 50)
    log.info("Edge-type composition audit")
    log.info("=" * 50)

    if all_edge_records:
        df_edges = pd.DataFrame(all_edge_records)
        df_edges.to_csv(out_dir / "edges_all_databases_annotated.csv", index=False)
        log.info("Combined annotated edge list: %d edges", len(df_edges))

        # Compute composition table
        composition_rows = []
        for db in df_edges["database"].unique():
            db_edges = df_edges[df_edges["database"] == db]
            total = len(db_edges)
            for cat in HARMONISED_CATEGORIES:
                n_cat = db_edges["harmonised_categories"].str.contains(cat, na=False).sum()
                composition_rows.append({
                    "database": db,
                    "harmonised_category": cat,
                    "edge_count": int(n_cat),
                    "fraction": round(n_cat / total, 4) if total else 0,
                })
            composition_rows.append({
                "database": db,
                "harmonised_category": "TOTAL",
                "edge_count": total,
                "fraction": 1.0,
            })

        df_comp = pd.DataFrame(composition_rows)
        df_comp.to_csv(out_dir / "edge_type_composition.csv", index=False)
        log.info("Edge composition table saved")
    else:
        log.warning("No edge records to compose — all databases skipped or failed")

    # ------------------------------------------------------------------
    # Network summary statistics table
    # ------------------------------------------------------------------
    if network_stats:
        df_stats = pd.DataFrame(network_stats)
        df_stats.to_csv(out_dir / "network_summary_stats.csv", index=False)
        log.info("\nNetwork Summary:")
        for s in network_stats:
            log.info("  %s: %d nodes, %d edges, %d isolates (%.1f%%), density=%.6f, LCC=%d (%.1f%%)",
                     s["label"], s["n_nodes"], s["n_edges"], s["n_isolates"],
                     s["isolate_fraction"] * 100, s["density"],
                     s["lcc_size"], s["lcc_fraction"] * 100)

    # ------------------------------------------------------------------
    # Step 2 summary JSON
    # ------------------------------------------------------------------
    summary = {
        "step": "02_network_reconstruction",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "gene_universe": {
            "name": args.universe_name,
            "source_file": str(args.gene_universe),
            "n_genes": len(gene_universe),
        },
        "parameters": {
            "kegg_pathway": args.kegg_pathway,
            "string_species": args.string_species,
            "string_threshold_low": args.string_threshold_low,
            "string_threshold_high": args.string_threshold_high,
        },
        "databases_queried": {
            "reactome": not args.skip_reactome,
            "kegg": not args.skip_kegg,
            "string": not args.skip_string,
        },
        "network_stats": network_stats,
        "harmonised_edge_categories": HARMONISED_CATEGORIES,
        "output_files": {
            "edge_lists": [f.name for f in out_dir.glob("edges_*.csv")],
            "graphml": [f.name for f in out_dir.glob("*.graphml")],
            "composition": "edge_type_composition.csv",
            "stats": "network_summary_stats.csv",
        },
    }

    with open(out_dir / "step2_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    # ------------------------------------------------------------------
    # Done
    # ------------------------------------------------------------------
    log.info("=" * 50)
    log.info("✓ Step 2: Per-Database Network Reconstruction — COMPLETE")
    log.info("  Output directory: %s", out_dir.resolve())
    log.info("=" * 50)

    return 0


if __name__ == "__main__":
    sys.exit(main())
