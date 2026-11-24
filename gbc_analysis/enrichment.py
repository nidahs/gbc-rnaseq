"""Pathway analysis with gseapy.

GSEA (pre-ranked): ranks *all* tested genes by the DESeq2 Wald statistic and
asks whether a gene set's members sit unusually high or low in that ranking.
It needs no significance cutoff, so it can detect coordinated small changes.

ORA (over-representation, Enrichr): asks whether a list of significant genes
contains more members of a gene set than expected by chance. This mirrors
the GO/KEGG enrichment reported in the paper (they used KOBAS).

Both download gene-set libraries from Enrichr, so they need internet access.
"""
from __future__ import annotations

from pathlib import Path

import gseapy as gp
import pandas as pd


def ranked_genes(results: pd.DataFrame) -> pd.Series:
    """Gene symbol -> Wald statistic, one entry per symbol."""
    r = results.dropna(subset=["stat"])
    r = r[r["gene_name"].notna() & (r["gene_name"] != "")]
    # several gene IDs can share a symbol: keep the strongest signal
    r = r.reindex(r["stat"].abs().sort_values(ascending=False).index)
    r = r.drop_duplicates("gene_name")
    return r.set_index("gene_name")["stat"].sort_values(ascending=False)


def gsea(results: pd.DataFrame, gene_set: str, outdir: Path, permutations: int,
         seed: int, threads: int) -> pd.DataFrame | None:
    try:
        res = gp.prerank(rnk=ranked_genes(results), gene_sets=gene_set,
                         outdir=str(outdir), permutation_num=permutations,
                         min_size=15, max_size=500, seed=seed, threads=threads,
                         verbose=False)
    except Exception as err:  # network problems, unknown library name, ...
        print(f"  GSEA with {gene_set} failed: {err}")
        return None
    table = res.res2d.copy()
    table["NES"] = pd.to_numeric(table["NES"], errors="coerce")
    return table.sort_values("NES", ascending=False)


def ora(genes: list[str], gene_set: str, outdir: Path) -> pd.DataFrame | None:
    if len(genes) < 5:
        print(f"  Only {len(genes)} genes: skipping ORA with {gene_set}")
        return None
    try:
        res = gp.enrichr(gene_list=genes, gene_sets=gene_set, organism="human",
                         outdir=str(outdir), no_plot=True)
    except Exception as err:
        print(f"  ORA with {gene_set} failed: {err}")
        return None
    return res.results.sort_values("Adjusted P-value")