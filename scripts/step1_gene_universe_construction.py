#!/usr/bin/env python3
"""
Step 1: Gene Universe Construction
====================================
Cross-Resource Sensitivity Analysis Pipeline — Step 1 of 10

Retrieves three gene universes from canonical sources, harmonises
identifiers to HGNC symbols, and produces per-gene provenance audit
tables reporting membership across MSigDB Hallmark, KEGG, and Reactome.

Gene Universes:
  1. MSigDB Hallmark PI3K_AKT_MTOR_SIGNALING  (primary, ~105 genes)
  2. KEGG hsa04151 full gene list              (secondary, ~350 genes)
  3. MSigDB Hallmark DNA_REPAIR                (replication, ~150 genes)

Provenance databases checked per gene:
  - MSigDB Hallmark membership (database-agnostic by construction)
  - KEGG hsa04151 membership
  - Reactome R-HSA-2219528 (PI3K/AKT Signalling in Cancer) membership

Execution modes:
  --mode live     Fetch gene lists from APIs (requires internet access)
  --mode offline  Use embedded reference lists (for air-gapped / proxy-restricted runs)
  --mode verify   Fetch live AND compare against embedded lists (recommended first run)

Usage:
  python step1_gene_universe_construction.py --outdir ./results/step1 --mode live
  python step1_gene_universe_construction.py --outdir ./results/step1 --mode verify

Requires: pandas, requests (for live/verify modes), mygene (for live/verify KEGG)
Install:  pip install pandas requests mygene
"""

import argparse
import json
import logging
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger("step1")


# ===================================================================
# EMBEDDED REFERENCE GENE LISTS
# ===================================================================
# These are the canonical lists retrieved on 2026-12-01.
# Each is verified against its source (see DATA_VERSIONS below).
# They serve as the offline fallback and as the verification target
# in --mode verify.
#
# Format: whitespace-separated HGNC symbols sorted alphabetically.
# ===================================================================

DATA_VERSIONS = {
    "msigdb": "v2024.1.Hs (Hallmark collection)",
    "kegg": "KEGG REST, retrieved 2026-12-01 (KEGG does not version-stamp pathways)",
    "reactome": "MSigDB C2:Reactome mirror of R-HSA-2219528, v2024.1.Hs",
    "note": (
        "Reactome provenance uses MSigDB's C2 Reactome collection rather than "
        "the Reactome ContentService API directly. The MSigDB mirror is "
        "re-curated from Reactome on each MSigDB release. For the OVHcloud "
        "production run, --mode live fetches directly from Reactome's "
        "ContentService API as the primary source."
    ),
}

# 1. MSigDB Hallmark PI3K_AKT_MTOR_SIGNALING — 105 genes
_HALLMARK_PI3K = (
    "ACACA ACTR2 ACTR3 ADCY2 AKT1 AKT1S1 AP2M1 ARF1 ARHGDIA ARPC3 "
    "ATF1 CAB39 CAB39L CALR CAMK4 CDK1 CDK2 CDK4 CDKN1A CDKN1B "
    "CFL1 CLTC CSNK2B CXCR4 DAPP1 DDIT3 DUSP3 E2F1 ECSIT EGFR "
    "EIF4E FASLG FGF17 FGF22 FGF6 GNA14 GNGT1 GRB2 GRK2 GSK3B "
    "HRAS HSP90B1 IL2RG IL4 IRAK4 ITPR2 LCK MAP2K3 MAP2K6 MAP3K7 "
    "MAPK1 MAPK10 MAPK8 MAPK9 MAPKAP1 MKNK1 MKNK2 MYD88 NCK1 NFKBIB "
    "NGF NOD1 PAK4 PDK1 PFN1 PIK3R3 PIKFYVE PIN1 PITX2 PLA2G12A "
    "PLCB1 PLCG1 PPP1CA PPP2R1B PRKAA2 PRKAG1 PRKAR2A PRKCB PTEN PTPN11 "
    "RAC1 RAF1 RALB RIPK1 RIT1 RPS6KA1 RPS6KA3 RPTOR SFN SLA "
    "SLC2A1 SMAD2 SQSTM1 STAT2 TBK1 THEM4 TIAM1 TNFRSF1A TRAF2 TRIB3 "
    "TSC2 UBE2D3 UBE2N VAV3 YWHAB"
)

# 2. KEGG hsa04151 — 358 unique genes (after composite resolution)
#    Composites resolved: C8orf44-SGK3 → SGK3 (readthrough locus)
#    Duplicates in KEGG source (BDNF, RELA) removed here.
_KEGG_HSA04151 = (
    "AKT1 AKT2 AKT3 ANGPT1 ANGPT2 ANGPT4 AREG ARTN ATF2 ATF4 ATF6B "
    "BAD BCL2 BCL2L1 BCL2L11 BDNF BRCA1 "
    "CASP9 CCND1 CCND2 CCND3 CCNE1 CCNE2 CD19 CDC37 CDK2 CDK4 CDK6 "
    "CDKN1A CDKN1B CHAD CHRM1 CHRM2 CHUK COL1A1 COL1A2 COL2A1 "
    "COL4A1 COL4A2 COL4A3 COL4A4 COL4A5 COL4A6 COL6A1 COL6A2 COL6A3 "
    "COL6A5 COL6A6 COL9A1 COL9A2 COL9A3 COMP CREB1 CREB3 CREB3L1 "
    "CREB3L2 CREB3L3 CREB3L4 CREB5 CRTC2 CSF1 CSF1R CSF3 CSF3R CSH1 "
    "CSH2 CSHL1 DDIT4 EFNA1 EFNA2 EFNA3 EFNA4 EFNA5 EGF EGFR "
    "EIF4B EIF4E EIF4E1B EIF4E2 EIF4EBP1 EPHA2 EPO EPOR ERBB2 ERBB3 "
    "ERBB4 EREG F2R FASLG FGF1 FGF2 FGF3 FGF4 FGF5 FGF6 FGF7 "
    "FGF8 FGF9 FGF10 FGF16 FGF17 FGF18 FGF19 FGF20 FGF21 FGF22 "
    "FGF23 FGFR1 FGFR2 FGFR3 FGFR4 FLT1 FLT3 FLT3LG FLT4 FN1 "
    "FOXO3 G6PC1 G6PC2 G6PC3 GDNF GH1 GH2 GHR GNB1 GNB2 GNB3 "
    "GNB4 GNB5 GNG2 GNG3 GNG4 GNG5 GNG7 GNG8 GNG10 GNG11 GNG12 "
    "GNG13 GNGT1 GNGT2 GRB2 GSK3B GYS1 GYS2 HGF HRAS HSP90AA1 "
    "HSP90AB1 HSP90B1 IBSP IFNA1 IFNA2 IFNA4 IFNA5 IFNA6 IFNA7 "
    "IFNA8 IFNA10 IFNA13 IFNA14 IFNA16 IFNA17 IFNA21 IFNAR1 IFNAR2 "
    "IFNB1 IGF1 IGF1R IGF2 IKBKB IKBKG IL2 IL2RA IL2RB IL2RG IL3 "
    "IL3RA IL4 IL4R IL6 IL6R IL7 IL7R INS INSR IRS1 ITGA1 ITGA2 "
    "ITGA2B ITGA3 ITGA4 ITGA5 ITGA6 ITGA7 ITGA8 ITGA9 ITGA10 ITGA11 "
    "ITGAV ITGB1 ITGB3 ITGB4 ITGB5 ITGB6 ITGB7 ITGB8 JAK1 JAK2 "
    "JAK3 KDR KIT KITLG KRAS LAMA1 LAMA2 LAMA3 LAMA4 LAMA5 LAMB1 "
    "LAMB2 LAMB3 LAMB4 LAMC1 LAMC2 LAMC3 LPAR1 LPAR2 LPAR3 LPAR4 "
    "LPAR5 LPAR6 MAGI1 MAGI2 MAP2K1 MAP2K2 MAPK1 MAPK3 MCL1 MDM2 "
    "MET MLST8 MTCP1 MTOR MYB MYC NFKB1 NGF NGFR NOS3 NRAS NR4A1 NRTN "
    "NTF3 NTF4 NTRK1 NTRK2 OSM OSMR PCK1 PCK2 PDGFA PDGFB "
    "PDGFC PDGFD PDGFRA PDGFRB PDPK1 PGF PHLPP1 PHLPP2 PIK3AP1 "
    "PIK3CA PIK3CB PIK3CD PIK3CG PIK3R1 PIK3R2 PIK3R3 PIK3R5 PIK3R6 "
    "PKN1 PKN2 PKN3 PPP2CA PPP2CB PPP2R1A PPP2R1B PPP2R2A PPP2R2B "
    "PPP2R2C PPP2R2D PPP2R3A PPP2R3B PPP2R3C PPP2R5A PPP2R5B PPP2R5C "
    "PPP2R5D PPP2R5E PRKAA1 PRKAA2 PRKCA PRL PRLR PSPN PTEN PTK2 "
    "RAC1 RAF1 RBL2 RELA RELN RET RHEB RPTOR RPS6 RPS6KB1 "
    "RPS6KB2 RXRA SGK1 SGK2 SGK3 SOS1 SOS2 SPP1 STK11 SYK "
    "TCL1A TCL1B TEK TGFA THBS1 THBS2 THBS3 THBS4 THEM4 TLR2 "
    "TLR4 TNC TNN TNR TNXB TP53 TSC1 TSC2 VEGFA VEGFB VEGFC "
    "VEGFD VTN VWF YWHAB YWHAE YWHAG YWHAH YWHAQ YWHAZ"
)

# 3. MSigDB Hallmark DNA_REPAIR — 150 genes
_HALLMARK_DNA_REPAIR = (
    "AAAS ADA ADCY6 ADRM1 AGO4 AK1 AK3 ALYREF APRT ARL6IP1 "
    "BCAM BCAP31 BOLA2 BRF2 CANT1 CCNO CDA CETN2 CLP1 CMPK2 "
    "COX17 CSTF3 DAD1 DCTN4 DDB1 DDB2 DGCR8 DGUOK DUT EDF1 "
    "EIF1B ELL ELOA ERCC1 ERCC2 ERCC3 ERCC4 ERCC5 ERCC8 FEN1 "
    "GMPR2 GPX4 GSDME GTF2A2 GTF2B GTF2F1 GTF2H1 GTF2H3 GTF2H5 "
    "GTF3C5 GUK1 HCLS1 HPRT1 IMPDH2 ITPA LIG1 MPC2 MPG MRPL40 "
    "NCBP2 NELFB NELFCD NELFE NFX1 NME1 NME3 NME4 NPR2 NT5C "
    "NT5C3A NUDT21 NUDT9 PCNA PDE4B PDE6G PNP POLA1 POLA2 POLB "
    "POLD1 POLD3 POLD4 POLE4 POLH POLL POLR1C POLR1D POLR1H POLR2A "
    "POLR2C POLR2D POLR2E POLR2F POLR2G POLR2H POLR2I POLR2J POLR2K "
    "POLR3C POLR3GL POM121 PRIM1 RAD51 RAD52 RAE1 RALA RBX1 REV3L "
    "RFC2 RFC3 RFC4 RFC5 RNMT RPA2 RPA3 RRM2B SAC3D1 SDCBP SEC61A1 "
    "SF3A3 SMAD5 SNAPC4 SNAPC5 SRSF6 SSRP1 STX3 SUPT4H1 SUPT5H "
    "SURF1 TAF10 TAF12 TAF13 TAF1C TAF6 TAF9 TARBP2 TK2 TMED2 "
    "TP53 TSG101 TYMS UMPS UPF3B USP11 VPS28 VPS37B VPS37D XPC "
    "ZNF707 ZWINT"
)

# 4. Reactome R-HSA-2219528 (provenance reference only, not a gene universe)
#    Source: MSigDB C2:Reactome collection (REACTOME_PI3K_AKT_SIGNALING_IN_CANCER)
_REACTOME_R_HSA_2219528 = (
    "AKT1 AKT1S1 AKT2 AKT3 AREG BAD BDNF BTC CASP9 CD19 CD28 CD80 "
    "CD86 CDKN1A CDKN1B CHUK CREB1 EGF EGFR EPGN ERBB2 ERBB3 ERBB4 "
    "EREG ESR1 ESR2 FGF1 FGF10 FGF16 FGF17 FGF18 FGF19 FGF2 FGF20 "
    "FGF22 FGF23 FGF3 FGF4 FGF5 FGF6 FGF7 FGF8 FGF9 FGFR1 FGFR2 "
    "FGFR3 FGFR4 FLT3 FLT3LG FOXO1 FOXO3 FOXO4 FOXO6 FRS2 FYN GAB1 "
    "GAB2 GRB2 GSK3A GSK3B HBEGF HGF ICOS IRS1 IRS2 KIT KITLG KL "
    "KLB LCK MAPKAP1 MDM2 MET MLST8 MTOR NR4A1 NRG1 NRG2 NRG3 NRG4 "
    "NTF3 NTF4 NTRK2 NTRK3 PDGFA PDGFB PDGFRA PDGFRB PDPK1 PIK3AP1 "
    "PIK3CA PIK3CB PIK3CD PIK3CG PIK3R1 PIK3R2 PIK3R3 PIK3R5 PIK3R6 "
    "PRR5 PTEN PTPN11 RAC1 RAC2 RHOG RICTOR RPS6KB2 SRC STRN TGFA "
    "TRAT1 TSC2 VAV1"
)

# Expected gene counts (for validation assertions)
EXPECTED_COUNTS = {
    "hallmark_pi3k": 105,
    "kegg_hsa04151": 358,
    "hallmark_dna_repair": 150,
    "reactome": 113,
}


# ===================================================================
# GENE LIST PARSING
# ===================================================================

def parse_genes(raw: str, label: str) -> set:
    """
    Parse a whitespace-separated gene-symbol string into a deduplicated set.
    Logs warnings for any duplicates found.
    """
    tokens = raw.split()
    counter = Counter(tokens)
    dupes = {k: v for k, v in counter.items() if v > 1}
    if dupes:
        log.warning(
            "%s: duplicate tokens in raw input (deduplicated automatically): %s",
            label, dupes,
        )
    genes = set(tokens)
    log.info("%s: %d unique genes parsed from %d tokens", label, len(genes), len(tokens))
    return genes


# ===================================================================
# LIVE FETCHING (--mode live / --mode verify)
# ===================================================================

def fetch_msigdb_geneset(geneset_name: str) -> set:
    """Fetch a gene set from MSigDB via the gseapy library."""
    try:
        import gseapy as gp
        lib = gp.get_library("h.all.v2024.1.Hs.symbols", organism="Human")
        key = [k for k in lib if geneset_name in k]
        if not key:
            raise ValueError(f"Gene set '{geneset_name}' not found in Hallmark library")
        genes = set(lib[key[0]])
        log.info("MSigDB live fetch [%s]: %d genes", geneset_name, len(genes))
        return genes
    except ImportError:
        log.error("gseapy not installed — run: pip install gseapy")
        raise
    except Exception as e:
        log.error("MSigDB fetch failed for %s: %s", geneset_name, e)
        raise


def fetch_kegg_hsa04151() -> set:
    """Fetch KEGG hsa04151 gene list via KEGG REST + mygene ID mapping."""
    import requests

    # Step 1: Get Entrez gene IDs linked to hsa04151
    log.info("Fetching KEGG hsa04151 gene links...")
    resp = requests.get("https://rest.kegg.jp/link/hsa/hsa04151", timeout=60)
    resp.raise_for_status()

    entrez_ids = set()
    for line in resp.text.strip().split("\n"):
        parts = line.strip().split("\t")
        if len(parts) == 2:
            entrez_ids.add(parts[1].replace("hsa:", ""))

    log.info("KEGG hsa04151: %d Entrez IDs retrieved", len(entrez_ids))

    # Step 2: Map Entrez IDs to HGNC symbols via mygene
    try:
        import mygene
    except ImportError:
        log.error("mygene not installed — run: pip install mygene")
        raise

    mg = mygene.MyGeneInfo()
    results = mg.querymany(
        list(entrez_ids), scopes="entrezgene", fields="symbol",
        species="human", returnall=True,
    )

    genes = set()
    unmapped = []
    for hit in results["out"]:
        if "symbol" in hit and not hit.get("notfound", False):
            genes.add(hit["symbol"])
        else:
            unmapped.append(str(hit.get("query", "?")))

    if unmapped:
        log.warning("KEGG: %d Entrez IDs could not be mapped: %s",
                     len(unmapped), unmapped[:10])

    log.info("KEGG hsa04151 live fetch: %d gene symbols", len(genes))
    return genes


def fetch_reactome_r_hsa_2219528() -> set:
    """
    Fetch Reactome R-HSA-2219528 participants via the ContentService API.
    Falls back to MSigDB C2 mirror if ContentService is unavailable.
    """
    import requests

    url = "https://reactome.org/ContentService/data/participants/R-HSA-2219528"
    try:
        log.info("Fetching Reactome R-HSA-2219528 via ContentService...")
        resp = requests.get(url, headers={"Accept": "application/json"}, timeout=60)
        resp.raise_for_status()
        data = resp.json()

        genes = set()
        uniprot_ids = []
        for entry in data:
            for ref in entry.get("refEntities", []):
                gene_names = ref.get("geneName", [])
                if gene_names:
                    genes.update(gene_names)
                elif ref.get("databaseName") == "UniProt" and ref.get("identifier"):
                    uniprot_ids.append(ref["identifier"])

        # Map remaining UniProt IDs
        if uniprot_ids:
            try:
                import mygene
                mg = mygene.MyGeneInfo()
                mg_results = mg.querymany(
                    uniprot_ids, scopes="uniprot", fields="symbol",
                    species="human", returnall=True,
                )
                for hit in mg_results["out"]:
                    if "symbol" in hit and not hit.get("notfound", False):
                        genes.add(hit["symbol"])
            except ImportError:
                log.warning("mygene not installed; %d UniProt IDs unmapped",
                            len(uniprot_ids))

        log.info("Reactome ContentService: %d genes", len(genes))
        return genes

    except Exception as e:
        log.warning("Reactome ContentService failed (%s), falling back to MSigDB C2", e)
        return fetch_msigdb_reactome_mirror()


def fetch_msigdb_reactome_mirror() -> set:
    """Fetch Reactome pathway from MSigDB C2 collection as fallback."""
    try:
        import gseapy as gp
        lib = gp.get_library("c2.cp.reactome.v2024.1.Hs.symbols", organism="Human")
        key = [k for k in lib if "PI3K_AKT_SIGNALING_IN_CANCER" in k]
        if not key:
            raise ValueError("Reactome PI3K/AKT set not found in MSigDB C2")
        genes = set(lib[key[0]])
        log.info("MSigDB C2 Reactome mirror: %d genes", len(genes))
        return genes
    except ImportError:
        log.error("gseapy not installed — run: pip install gseapy")
        raise


# ===================================================================
# PROVENANCE AUDIT TABLE
# ===================================================================

def build_provenance_table(
    universe_name: str,
    universe_genes: set,
    hallmark_pi3k_set: set,
    kegg_set: set,
    reactome_set: set,
    hallmark_dna_set: set,
) -> pd.DataFrame:
    """
    Build a provenance audit table for one gene universe.

    Reports per-gene membership in all four reference sets (the three
    PI3K pathway databases + DNA_REPAIR), plus a pi3k_pathway_source_count
    summarising how many PI3K databases agree on each gene.
    """
    rows = []
    for gene in sorted(universe_genes):
        in_hallmark_pi3k = gene in hallmark_pi3k_set
        in_kegg = gene in kegg_set
        in_reactome = gene in reactome_set
        in_dna_repair = gene in hallmark_dna_set

        rows.append({
            "gene_symbol": gene,
            "in_MSigDB_Hallmark_PI3K": in_hallmark_pi3k,
            "in_KEGG_hsa04151": in_kegg,
            "in_Reactome_R_HSA_2219528": in_reactome,
            "in_MSigDB_Hallmark_DNA_REPAIR": in_dna_repair,
            "pi3k_pathway_source_count": sum([
                in_hallmark_pi3k,
                in_kegg,
                in_reactome,
            ]),
            "gene_universe": universe_name,
        })

    return pd.DataFrame(rows)


# ===================================================================
# VALIDATION
# ===================================================================

def validate_gene_set(genes: set, label: str, expected_n: int, tolerance: int = 5):
    """
    Validate a gene set against expected size with tolerance.
    Raises AssertionError if the count is outside the tolerance band.
    """
    n = len(genes)
    if abs(n - expected_n) > tolerance:
        raise AssertionError(
            f"VALIDATION FAILED: {label} has {n} genes, "
            f"expected {expected_n} ± {tolerance}"
        )
    if n != expected_n:
        log.warning(
            "%s: gene count %d differs from reference %d (within tolerance ±%d)",
            label, n, expected_n, tolerance,
        )
    else:
        log.info("%s: gene count %d matches expected %d ✓", label, n, expected_n)


def validate_no_empty_symbols(genes: set, label: str):
    """Check for empty strings or whitespace-only symbols."""
    bad = {g for g in genes if not g or not g.strip()}
    if bad:
        raise AssertionError(
            f"VALIDATION FAILED: {label} contains empty/whitespace symbols: {bad}"
        )


def compare_live_vs_embedded(live: set, embedded: set, label: str):
    """Compare a live-fetched set against the embedded reference."""
    only_live = live - embedded
    only_embedded = embedded - live
    if only_live or only_embedded:
        log.warning(
            "%s: live vs embedded mismatch — only-live: %s, only-embedded: %s",
            label, sorted(only_live) if only_live else "∅",
            sorted(only_embedded) if only_embedded else "∅",
        )
    else:
        log.info("%s: live fetch matches embedded reference exactly ✓", label)
    return only_live, only_embedded


# ===================================================================
# MAIN
# ===================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Step 1: Gene Universe Construction",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--outdir", type=str, default="./results/step1",
        help="Output directory (created if needed). Default: ./results/step1",
    )
    parser.add_argument(
        "--mode", choices=["live", "offline", "verify"], default="offline",
        help=(
            "live: fetch from APIs; offline: use embedded lists; "
            "verify: fetch live AND compare (default: offline)"
        ),
    )
    args = parser.parse_args()

    out_dir = Path(args.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)
    log.info("Output directory: %s", out_dir.resolve())
    log.info("Mode: %s", args.mode)

    # ------------------------------------------------------------------
    # 1. Load gene sets
    # ------------------------------------------------------------------
    log.info("=" * 60)
    log.info("PHASE 1: Loading gene sets")
    log.info("=" * 60)

    # Always parse embedded lists (used in offline and verify modes)
    emb_hallmark_pi3k = parse_genes(_HALLMARK_PI3K, "Hallmark_PI3K [embedded]")
    emb_kegg = parse_genes(_KEGG_HSA04151, "KEGG_hsa04151 [embedded]")
    emb_dna_repair = parse_genes(_HALLMARK_DNA_REPAIR, "Hallmark_DNA_REPAIR [embedded]")
    emb_reactome = parse_genes(_REACTOME_R_HSA_2219528, "Reactome [embedded]")

    if args.mode == "offline":
        hallmark_pi3k = emb_hallmark_pi3k
        kegg_hsa04151 = emb_kegg
        hallmark_dna_repair = emb_dna_repair
        reactome_genes = emb_reactome
        fetch_source = "embedded"

    elif args.mode in ("live", "verify"):
        log.info("Fetching gene sets from live APIs...")
        hallmark_pi3k = fetch_msigdb_geneset("PI3K_AKT_MTOR")
        kegg_hsa04151 = fetch_kegg_hsa04151()
        hallmark_dna_repair = fetch_msigdb_geneset("DNA_REPAIR")
        reactome_genes = fetch_reactome_r_hsa_2219528()
        fetch_source = "live"

        if args.mode == "verify":
            log.info("--- Verification: comparing live vs embedded ---")
            compare_live_vs_embedded(hallmark_pi3k, emb_hallmark_pi3k, "Hallmark PI3K")
            compare_live_vs_embedded(kegg_hsa04151, emb_kegg, "KEGG hsa04151")
            compare_live_vs_embedded(hallmark_dna_repair, emb_dna_repair, "DNA_REPAIR")
            compare_live_vs_embedded(reactome_genes, emb_reactome, "Reactome")

    # ------------------------------------------------------------------
    # 2. Validate
    # ------------------------------------------------------------------
    log.info("=" * 60)
    log.info("PHASE 2: Validation")
    log.info("=" * 60)

    validate_no_empty_symbols(hallmark_pi3k, "Hallmark PI3K")
    validate_no_empty_symbols(kegg_hsa04151, "KEGG hsa04151")
    validate_no_empty_symbols(hallmark_dna_repair, "Hallmark DNA_REPAIR")
    validate_no_empty_symbols(reactome_genes, "Reactome")

    # Tolerance is tighter for embedded (0) since we control those lists
    tol = 0 if args.mode == "offline" else 15
    validate_gene_set(hallmark_pi3k, "Hallmark PI3K", EXPECTED_COUNTS["hallmark_pi3k"], tol)
    validate_gene_set(kegg_hsa04151, "KEGG hsa04151", EXPECTED_COUNTS["kegg_hsa04151"], tol)
    validate_gene_set(hallmark_dna_repair, "DNA_REPAIR", EXPECTED_COUNTS["hallmark_dna_repair"], tol)
    validate_gene_set(reactome_genes, "Reactome", EXPECTED_COUNTS["reactome"], tol)

    # ------------------------------------------------------------------
    # 3. Build provenance audit tables
    # ------------------------------------------------------------------
    log.info("=" * 60)
    log.info("PHASE 3: Building provenance audit tables")
    log.info("=" * 60)

    universes = [
        ("Hallmark_PI3K_AKT_MTOR", hallmark_pi3k, "primary"),
        ("KEGG_hsa04151", kegg_hsa04151, "secondary"),
        ("Hallmark_DNA_REPAIR", hallmark_dna_repair, "replication"),
    ]

    dfs = {}
    for uname, ugenes, role in universes:
        df = build_provenance_table(
            uname, ugenes,
            hallmark_pi3k, kegg_hsa04151, reactome_genes, hallmark_dna_repair,
        )
        dfs[uname] = df
        log.info("%s (%s): %d genes, provenance table built", uname, role, len(df))

    # ------------------------------------------------------------------
    # 4. Summary statistics
    # ------------------------------------------------------------------
    log.info("=" * 60)
    log.info("PHASE 4: Summary statistics")
    log.info("=" * 60)

    for uname, df in dfs.items():
        n = len(df)
        n_h = int(df["in_MSigDB_Hallmark_PI3K"].sum())
        n_k = int(df["in_KEGG_hsa04151"].sum())
        n_r = int(df["in_Reactome_R_HSA_2219528"].sum())
        n_all3 = int((df["pi3k_pathway_source_count"] == 3).sum())
        n_one = int((df["pi3k_pathway_source_count"] == 1).sum())
        log.info(
            "  %s: n=%d | Hallmark=%d KEGG=%d Reactome=%d | "
            "all3=%d only1=%d",
            uname, n, n_h, n_k, n_r, n_all3, n_one,
        )

    # Cross-universe overlap
    log.info("Cross-universe overlap:")
    pairs = [
        ("Hallmark_PI3K_AKT_MTOR", "KEGG_hsa04151"),
        ("Hallmark_PI3K_AKT_MTOR", "Hallmark_DNA_REPAIR"),
        ("KEGG_hsa04151", "Hallmark_DNA_REPAIR"),
    ]
    universe_sets = {
        "Hallmark_PI3K_AKT_MTOR": hallmark_pi3k,
        "KEGG_hsa04151": kegg_hsa04151,
        "Hallmark_DNA_REPAIR": hallmark_dna_repair,
    }
    for a, b in pairs:
        sa, sb = universe_sets[a], universe_sets[b]
        overlap = sa & sb
        union = sa | sb
        jacc = len(overlap) / len(union) if union else 0.0
        log.info("  %s ∩ %s: %d shared (Jaccard=%.3f)", a, b, len(overlap), jacc)

    # ------------------------------------------------------------------
    # 5. Save outputs
    # ------------------------------------------------------------------
    log.info("=" * 60)
    log.info("PHASE 5: Saving outputs")
    log.info("=" * 60)

    # Gene universe lists
    slug_map = {
        "Hallmark_PI3K_AKT_MTOR": ("hallmark_pi3k_akt_mtor", hallmark_pi3k),
        "KEGG_hsa04151": ("kegg_hsa04151", kegg_hsa04151),
        "Hallmark_DNA_REPAIR": ("hallmark_dna_repair", hallmark_dna_repair),
    }
    for uname, (slug, genes) in slug_map.items():
        path = out_dir / f"gene_universe_{slug}.txt"
        with open(path, "w") as f:
            for g in sorted(genes):
                f.write(g + "\n")
        log.info("  %s: %d genes", path.name, len(genes))

    # Reactome provenance reference
    path_react = out_dir / "gene_universe_reactome_r_hsa_2219528.txt"
    with open(path_react, "w") as f:
        for g in sorted(reactome_genes):
            f.write(g + "\n")
    log.info("  %s: %d genes", path_react.name, len(reactome_genes))

    # Per-universe provenance audit CSVs
    for uname, df in dfs.items():
        slug = slug_map[uname][0]
        path = out_dir / f"provenance_audit_{slug}.csv"
        df.to_csv(path, index=False)
        log.info("  %s: %d rows", path.name, len(df))

    # Combined provenance table
    df_all = pd.concat(list(dfs.values()), ignore_index=True)
    path_all = out_dir / "provenance_audit_combined.csv"
    df_all.to_csv(path_all, index=False)
    log.info("  %s: %d rows", path_all.name, len(df_all))

    # Step 1 summary JSON
    summary = {
        "step": "01_gene_universe_construction",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "mode": args.mode,
        "fetch_source": fetch_source,
        "data_versions": DATA_VERSIONS,
        "gene_universes": {},
        "provenance_reference_databases": {
            "reactome": {
                "pathway": "R-HSA-2219528 (PI3K/AKT Signalling in Cancer)",
                "source": DATA_VERSIONS["reactome"],
                "n_genes": len(reactome_genes),
                "gene_list_file": "gene_universe_reactome_r_hsa_2219528.txt",
            },
        },
        "id_harmonisation": {
            "method": (
                "HGNC symbols used natively from MSigDB and KEGG; "
                "Reactome via MSigDB C2 mirror (offline) or ContentService API (live)"
            ),
            "composite_entries_resolved": [
                "C8orf44-SGK3 → SGK3 (readthrough locus)",
            ],
        },
        "cross_universe_overlap": {},
    }

    for uname, (slug, genes) in slug_map.items():
        role = {"Hallmark_PI3K_AKT_MTOR": "primary", "KEGG_hsa04151": "secondary",
                "Hallmark_DNA_REPAIR": "replication"}[uname]
        source = {
            "Hallmark_PI3K_AKT_MTOR": "MSigDB Hallmark PI3K_AKT_MTOR_SIGNALING",
            "KEGG_hsa04151": "KEGG hsa04151 (PI3K-AKT Signaling Pathway)",
            "Hallmark_DNA_REPAIR": "MSigDB Hallmark DNA_REPAIR",
        }[uname]
        df = dfs[uname]
        summary["gene_universes"][slug] = {
            "source": source,
            "role": role,
            "n_genes": len(genes),
            "gene_list_file": f"gene_universe_{slug}.txt",
            "provenance_file": f"provenance_audit_{slug}.csv",
            "provenance_summary": {
                "in_hallmark_pi3k": int(df["in_MSigDB_Hallmark_PI3K"].sum()),
                "in_kegg_hsa04151": int(df["in_KEGG_hsa04151"].sum()),
                "in_reactome": int(df["in_Reactome_R_HSA_2219528"].sum()),
                "in_all_3_pi3k_sources": int((df["pi3k_pathway_source_count"] == 3).sum()),
                "in_exactly_1_pi3k_source": int((df["pi3k_pathway_source_count"] == 1).sum()),
            },
        }

    for a, b in pairs:
        sa, sb = universe_sets[a], universe_sets[b]
        overlap = sa & sb
        union = sa | sb
        key = f"{a}_vs_{b}"
        summary["cross_universe_overlap"][key] = {
            "shared_genes": len(overlap),
            "jaccard": round(len(overlap) / len(union), 4) if union else 0.0,
            "shared_gene_list": sorted(overlap) if len(overlap) <= 50 else f"{len(overlap)} genes (see CSV)",
        }

    path_json = out_dir / "step1_summary.json"
    with open(path_json, "w") as f:
        json.dump(summary, f, indent=2)
    log.info("  %s", path_json.name)

    # ------------------------------------------------------------------
    # Done
    # ------------------------------------------------------------------
    log.info("=" * 60)
    log.info("✓ Step 1: Gene Universe Construction — COMPLETE")
    log.info("  Output directory: %s", out_dir.resolve())
    log.info("=" * 60)

    return 0


if __name__ == "__main__":
    sys.exit(main())
