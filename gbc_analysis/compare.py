"""Compare our results with the numbers reported in the original paper.

The paper's numbers come from the "paper:" section of config.yaml, so this
works for any study: put in that paper's DEG counts and genes of interest.
"""
from __future__ import annotations   # lets us write types like "int | None"

import pandas as pd                  # tables

from .config import PaperResults             # the "paper:" settings (step 2)
from .de import DifferentialExpression       # our DESeq2 results (step 4)


def deg_counts(de: DifferentialExpression, paper: PaperResults,
               padj_cutoff: float, lfc_cutoff: float) -> pd.DataFrame:
    """Number of up/down genes: ours, ours at the paper's cutoff, and the paper's."""
    # 1) ours, with our own cutoff (adjusted p-value)
    ours = de.count_degs(lfc_cutoff, padj_cutoff=padj_cutoff)
    # 2) ours again, but with the paper's cutoff (unadjusted p-value), for a fair comparison
    ours_paper_cut = de.count_degs(paper.lfc_cutoff, pvalue_cutoff=paper.pvalue_cutoff)

    rows = [
        {"analysis": f"This analysis (padj < {padj_cutoff}, |log2FC| > {lfc_cutoff:g})",
         "total": ours["total"], "up": ours["up"], "down": ours["down"]},
        {"analysis": f"This analysis at the paper's cutoff "
                     f"(P < {paper.pvalue_cutoff}, |log2FC| > {paper.lfc_cutoff:g})",
         "total": ours_paper_cut["total"], "up": ours_paper_cut["up"],
         "down": ours_paper_cut["down"]},
        # 3) the paper's own numbers, copied from config.yaml (None if not given)
        {"analysis": f"Paper: {paper.citation}",
         "total": paper.n_degs, "up": paper.n_up, "down": paper.n_down},
    ]
    return pd.DataFrame(rows)


def paper_genes(results: pd.DataFrame, genes: list[str], padj_cutoff: float) -> pd.DataFrame:
    """Look up each of the paper's up-regulated genes in our results."""
    rows = []
    for gene in genes:
        # all rows for this gene symbol (rarely more than one gene ID)
        hits = results[results["gene_name"] == gene]
        if hits.empty:
            # e.g. a typo in config.yaml, or the gene was removed by filtering
            rows.append({"gene": gene, "log2FoldChange": None, "padj": None,
                         "same_direction": False, "significant": False,
                         "note": "not found in our results"})
            continue
        # if a symbol has several gene IDs, keep the one with the smallest padj
        row = hits.sort_values("padj").iloc[0]
        lfc = row["log2FoldChange"]
        padj = row["padj"]
        rows.append({"gene": gene,
                     "log2FoldChange": round(lfc, 2),
                     "padj": padj,
                     "same_direction": bool(lfc > 0),        # the paper found these UP in tumor
                     "significant": bool(padj < padj_cutoff), # NaN padj counts as not significant
                     "note": ""})
    return pd.DataFrame(rows)


def summary(gene_table: pd.DataFrame) -> str:
    """One line for the terminal, e.g. '7 of 7 paper genes go the same direction; 1 of 7 significant'."""
    n = len(gene_table)
    same = int(gene_table["same_direction"].sum())
    sig = int(gene_table["significant"].sum())
    return f"{same} of {n} paper genes go the same direction; {sig} of {n} significant"