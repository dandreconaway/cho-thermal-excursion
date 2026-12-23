"""
genesets.py
-----------
Curated gene sets and a local hypergeometric over-representation test.

GSEApy queries Enrichr over the network, which makes a pipeline that depends on
it non-reproducible offline and silently sensitive to library updates. These
frozen sets cover the processes the hypothesis in Part 1 names in advance, plus
the controls needed to show the response is specific rather than a generic
stress smear.

Sets are human gene symbols. Chinese hamster orthologs carry the same symbol in
title case in the CHO-K1 annotation for the large majority of entries, so
matching is done on the upper-cased symbol.

The heat shock set is the positive control for the whole pipeline: if a heat
experiment does not recover it, the pipeline is wrong, not the biology.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

GENE_SETS: dict[str, list[str]] = {
    "Heat shock response and chaperones": [
        "HSPA1A", "HSPA1B", "HSPA4", "HSPA5", "HSPA8", "HSPA9", "HSPH1", "HSPB1",
        "HSP90AA1", "HSP90AB1", "HSPD1", "HSPE1", "DNAJA1", "DNAJA4", "DNAJB1",
        "DNAJB4", "DNAJB6", "BAG3", "CRYAB", "SERPINH1", "AHSA1", "CHORDC1",
        "STIP1", "FKBP4", "HSF1", "CACYBP", "UBB", "ST13",
    ],
    "Unfolded protein response": [
        "XBP1", "ATF4", "ATF6", "ERN1", "EIF2AK3", "DDIT3", "HERPUD1", "ASNS",
        "TRIB3", "PPP1R15A", "WFS1", "SEC63", "DNAJC10", "ATF3", "SESN2", "CHAC1",
        "EDEM1", "SEL1L",
    ],
    "Oxidative stress response": [
        "HMOX1", "NQO1", "TXN", "TXNRD1", "SOD1", "SOD2", "CAT", "GPX1", "GPX4",
        "PRDX1", "PRDX6", "GCLM", "GCLC", "SLC7A11", "SRXN1", "NFE2L2", "KEAP1",
    ],
    "Membrane lipid and fatty acid metabolism": [
        "SCD", "SCD5", "FASN", "ACACA", "ACSL1", "ACSL3", "ACSL4", "ELOVL1",
        "ELOVL5", "ELOVL6", "SREBF1", "SREBF2", "INSIG1", "FADS1", "FADS2",
        "LPIN1", "AGPAT3", "CEPT1", "PLD3", "SGMS1", "SPTLC1", "SPTLC2", "DEGS1",
    ],
    "Cholesterol biosynthesis": [
        "HMGCR", "HMGCS1", "SQLE", "FDFT1", "FDPS", "IDI1", "LSS", "DHCR7",
        "DHCR24", "MVD", "MVK", "MSMO1", "NSDHL", "CYP51A1", "LDLR", "INSIG1",
    ],
    "Regulation of apoptosis": [
        "BCL2", "BCL2L1", "MCL1", "BAX", "BAK1", "BID", "BAD", "CASP3", "CASP7",
        "CASP9", "CASP8", "BIRC5", "XIAP", "TP53", "CFLAR", "BCL2L11", "PMAIP1",
        "BBC3", "APAF1", "GADD45A", "GADD45B",
    ],
    "Cell cycle and proliferation": [
        "CCNA2", "CCNB1", "CCND1", "CCNE1", "CDK1", "CDK2", "CDK4", "CDK6",
        "MKI67", "PCNA", "MCM2", "MCM3", "MCM5", "MCM7", "AURKA", "AURKB",
        "PLK1", "TOP2A", "BUB1", "CDC20", "RRM2", "TYMS", "CDKN1A", "CDKN1B",
    ],
    "Cytoplasmic translation and ribosome": [
        "RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL10", "RPL13", "RPS2", "RPS3",
        "RPS6", "RPS8", "RPS15", "EIF4E", "EIF4G1", "EIF4A1", "EEF1A1", "EEF2",
        "EIF2S1", "EIF2S2", "EIF3A", "EIF3B", "EIF5A",
    ],
    "Protein degradation and ubiquitin": [
        "UBB", "UBC", "UBA1", "UBE2D1", "UBE2K", "PSMA1", "PSMA4", "PSMB1",
        "PSMB5", "PSMC1", "PSMD1", "PSMD4", "STUB1", "VCP", "NPLOC4", "UFD1",
        "SQSTM1", "HERC2",
    ],
    "Autophagy and lysosome": [
        "MAP1LC3B", "GABARAP", "GABARAPL1", "ATG3", "ATG5", "ATG7", "ATG12",
        "BECN1", "SQSTM1", "LAMP1", "LAMP2", "CTSB", "CTSD", "CTSL", "TFEB",
        "WIPI1",
    ],
    "DNA damage response": [
        "ATM", "ATR", "CHEK1", "CHEK2", "H2AX", "MDM2", "RAD51", "BRCA1",
        "BRCA2", "XRCC1", "PARP1", "LIG4", "TP53BP1", "GADD45A", "DDB2",
    ],
    "Inflammatory and NF-kB signalling": [
        "NFKB1", "NFKB2", "RELA", "RELB", "NFKBIA", "NFKBIE", "TNFAIP3", "IL6",
        "CXCL8", "CCL2", "TRAF1", "TRAF2", "BIRC3", "TNF", "IRF1",
    ],
}


def ora(hits, universe, gene_sets: dict[str, list[str]] | None = None,
        min_set_size: int = 3) -> pd.DataFrame:
    """Hypergeometric over-representation against the curated sets.

    `universe` must be the genes that survived the abundance filter and were
    actually tested, not the whole annotation. Using the whole annotation would
    let the expression filter masquerade as enrichment.
    """
    gene_sets = gene_sets or GENE_SETS
    hits = {str(g).upper() for g in hits if g and str(g) != "nan"}
    universe = {str(g).upper() for g in universe if g and str(g) != "nan"}
    hits &= universe
    N, n = len(universe), len(hits)

    rows = []
    for name, members in gene_sets.items():
        in_universe = universe & {m.upper() for m in members}
        K = len(in_universe)
        if K < min_set_size:
            continue
        overlap = hits & in_universe
        k = len(overlap)
        p = stats.hypergeom.sf(k - 1, N, K, n) if k else 1.0
        expected = K * n / N if N else np.nan
        rows.append({"Term": name, "set_size_in_universe": K, "n_hits_in_set": k,
                     "expected": round(expected, 2),
                     "fold_enrichment": round(k / expected, 2) if expected else np.nan,
                     "pvalue": p, "Overlap": f"{k}/{K}",
                     "genes": ";".join(sorted(overlap))})

    df = pd.DataFrame(rows)
    if df.empty:
        return df
    p = df["pvalue"].values
    order = np.argsort(p)
    adj = np.empty_like(p)
    ranked = p[order] * len(p) / (np.arange(len(p)) + 1)
    adj[order] = np.clip(np.minimum.accumulate(ranked[::-1])[::-1], 0, 1)
    df["Adjusted P-value"] = adj
    return df.sort_values("pvalue").reset_index(drop=True)
