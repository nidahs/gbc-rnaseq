""""Pathway analysis with gseapy.

GSEA (pre-ranked): ranks *all* tested genes by the DESeq2 Wald statistic and
asks whether a gene set's members sit unusually high or low in that ranking.
It needs no significance cutoff, so it can detect coordinated small changes.

ORA (over-representation, Enrichr): asks whether a list of significant genes
contains more members of a gene set than expected by chance. This mirrors
the GO/KEGG enrichment reported in the paper (they used KOBAS).

Both download gene-set libraries from Enrichr, so they need internet access.
"""
from __future__ import annotations   # lets us write types like "pd.DataFrame | None"

from pathlib import Path             # for file/folder paths

import gseapy as gp                  # the GSEA / Enrichr package
import pandas as pd                  # tables


def ranked_genes(results: pd.DataFrame) -> pd.Series:
    """Gene symbol -> Wald statistic, one entry per symbol."""
    # drop genes with no test statistic (DESeq2 leaves some as NaN)
    r = results.dropna(subset=["stat"])
    # drop genes with no gene symbol, because gene sets use symbols (e.g. "TP53")
    r = r[r["gene_name"].notna() & (r["gene_name"] != "")]
    # several gene IDs can share a symbol: sort by strongest signal first...
    r = r.reindex(r["stat"].abs().sort_values(ascending=False).index)
    # ...then keep only the first (strongest) row for each symbol
    r = r.drop_duplicates("gene_name")
    # return symbol -> stat, sorted from most up (top) to most down (bottom)
    return r.set_index("gene_name")["stat"].sort_values(ascending=False)


def gsea(results: pd.DataFrame, gene_set: str, outdir: Path, permutations: int,
         min_size: int, max_size: int, seed: int, threads: int) -> pd.DataFrame | None:
    """Run pre-ranked GSEA for one gene-set library. Returns None if it fails."""
    try:
        res = gp.prerank(rnk=ranked_genes(results),   # the ranked gene list
                         gene_sets=gene_set,           # library name, e.g. MSigDB_Hallmark_2020
                         outdir=str(outdir),           # where gseapy writes its own files
                         permutation_num=permutations, # shuffles used to compute p-values
                         min_size=min_size,            # skip gene sets smaller than this
                         max_size=max_size,            # skip gene sets larger than this
                         seed=seed,                    # same seed = same results every run
                         threads=threads,              # CPU cores to use
                         verbose=False)                # don't print progress messages
    except Exception as err:  # network problems, unknown library name, ...
        print(f"  GSEA with {gene_set} failed: {err}")
        return None
    table = res.res2d.copy()                                         # the results table
    table["NES"] = pd.to_numeric(table["NES"], errors="coerce")      # make sure NES is a number
    return table.sort_values("NES", ascending=False)                 # most up-enriched first


def ora(genes: list[str], gene_set: str, organism: str, outdir: Path) -> pd.DataFrame | None:
    """Run Enrichr over-representation for one gene list. Returns None if it fails."""
    # too few genes gives meaningless results, so skip
    if len(genes) < 5:
        print(f"  Only {len(genes)} genes: skipping ORA with {gene_set}")
        return None
    try:
        res = gp.enrichr(gene_list=genes,        # e.g. the significant up-regulated genes
                         gene_sets=gene_set,     # library name, e.g. GO_Biological_Process_2023
                         organism=organism,      # from config.yaml, e.g. human or mouse
                         outdir=str(outdir),     # where gseapy writes its own files
                         no_plot=True)           # we don't need gseapy's plots
    except Exception as err:
        print(f"  ORA with {gene_set} failed: {err}")
        return None
    return res.results.sort_values("Adjusted P-value")   # most significant first