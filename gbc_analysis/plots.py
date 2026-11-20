"""Figures: PCA, volcano plot, heatmap of top DEGs, GSEA bar chart."""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA

COLORS = {"tumor": "#C0392B", "adjacent": "#2E86C1"}
UP, DOWN, NS = "#C0392B", "#2E86C1", "#B3B3B3"


def _label(metadata: pd.DataFrame, sample: str) -> str:
    return metadata.loc[sample, "geo_title"] if "geo_title" in metadata else sample


def _color(level: str, i: int) -> str:
    return COLORS.get(level, sns.color_palette("tab10")[i % 10])


def pca(vst: pd.DataFrame, metadata: pd.DataFrame, condition_column: str,
        top_n: int, out: Path) -> pd.DataFrame:
    """PCA on the `top_n` most variable genes (as DESeq2's plotPCA does)."""
    genes = vst.var(axis=0).sort_values(ascending=False).index
    top = genes if top_n is None else genes[:top_n]
    model = PCA(n_components=2)
    coords = model.fit_transform(vst[top] - vst[top].mean(axis=0))
    var = model.explained_variance_ratio_ * 100
    pcs = pd.DataFrame(coords, index=vst.index, columns=["PC1", "PC2"])
    pcs[condition_column] = metadata.loc[pcs.index, condition_column]
    if "patient" in metadata:
        pcs["patient"] = metadata.loc[pcs.index, "patient"]

    fig, ax = plt.subplots(figsize=(6, 5))
    markers = dict(zip(sorted(pcs.get("patient", pd.Series(["all"])).unique()), "osD^vP*X"))
    for i, level in enumerate(sorted(pcs[condition_column].unique())):
        sub = pcs[pcs[condition_column] == level]
        for sample, row in sub.iterrows():
            ax.scatter(row.PC1, row.PC2, s=90, color=_color(level, i),
                       marker=markers.get(row.get("patient", "all"), "o"),
                       edgecolor="black", linewidth=0.5,
                       label=level if sample == sub.index[0] else None)
            ax.annotate(_label(metadata, sample), (row.PC1, row.PC2),
                        xytext=(5, 5), textcoords="offset points", fontsize=8)
    if "patient" in pcs:
        for patient, sub in pcs.groupby("patient"):
            if len(sub) == 2:  # connect each tumor/adjacent pair
                ax.plot(sub.PC1, sub.PC2, color="grey", lw=0.8, ls="--", zorder=0)
    ax.set_xlabel(f"PC1 ({var[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({var[1]:.1f}% variance)")
    ax.set_title(f"PCA of all {len(top)} genes (VST)" if top_n is None
                 else f"PCA of top {len(top)} variable genes (VST)")
    ax.legend(title=condition_column, frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    pcs.attrs["explained_variance"] = var
    return pcs


def volcano(results: pd.DataFrame, padj_cutoff: float, lfc_cutoff: float,
            label_genes: list[str], out: Path, title: str) -> None:
    r = results.dropna(subset=["padj"]).copy()
    r["neglog10"] = -np.log10(r["padj"].clip(lower=1e-300))
    sig = (r["padj"] < padj_cutoff) & (r["log2FoldChange"].abs() > lfc_cutoff)
    colors = np.where(sig & (r["log2FoldChange"] > 0), UP,
                      np.where(sig, DOWN, NS))

    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    ax.scatter(r["log2FoldChange"], r["neglog10"], c=colors, s=6, alpha=0.6,
               linewidths=0, rasterized=True)
    ax.axhline(-np.log10(padj_cutoff), color="black", lw=0.6, ls="--")
    for x in (-lfc_cutoff, lfc_cutoff):
        ax.axvline(x, color="black", lw=0.6, ls="--")
    hits = r[r["gene_name"].isin(label_genes)]
    ax.scatter(hits["log2FoldChange"], hits["neglog10"], s=30,
               facecolor="none", edgecolor="black", linewidth=0.8)
    # stack labels above the points, each with a thin line to its gene,
    # so labels for genes that sit close together do not overlap
    for i, (_, row) in enumerate(hits.sort_values("log2FoldChange").iterrows()):
        ax.annotate(row["gene_name"], (row["log2FoldChange"], row["neglog10"]),
                    xytext=(-40 + 18 * i, 25 + 13 * i), textcoords="offset points",
                    fontsize=8, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color="black", lw=0.5))
    n_up = int((sig & (r["log2FoldChange"] > 0)).sum())
    n_down = int((sig & (r["log2FoldChange"] < 0)).sum())
    ax.set_title(f"{title}\n{n_up} up, {n_down} down "
                 f"(padj < {padj_cutoff}, |log2FC| > {lfc_cutoff})", fontsize=10)
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10 adjusted p-value")
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)


def heatmap(vst: pd.DataFrame, significant: pd.DataFrame, metadata: pd.DataFrame,
            condition_column: str, top_n: int, out: Path) -> None:
    """Z-scored expression of the top DEGs (rows) across samples (columns)."""
    genes = significant.sort_values("padj").index[:top_n]
    if len(genes) < 2:
        print("  Fewer than 2 significant genes: skipping heatmap")
        return
    order = metadata.sort_values([condition_column] +
                                 (["patient"] if "patient" in metadata else [])).index
    mat = vst.loc[order, genes].T
    mat.index = significant.loc[genes, "gene_name"].values
    mat.columns = [_label(metadata, s) for s in order]
    levels = sorted(metadata[condition_column].unique())
    col_colors = [_color(metadata.loc[s, condition_column],
                         levels.index(metadata.loc[s, condition_column]))
                  for s in order]

    grid = sns.clustermap(mat, z_score=0, cmap="RdBu_r", center=0, vmin=-2, vmax=2,
                          col_cluster=True, row_cluster=True, col_colors=col_colors,
                          yticklabels=len(genes) <= 60,
                          figsize=(7, max(6, len(genes) * 0.18)),
                          cbar_kws={"label": "z-score"})
    grid.figure.suptitle(f"Top {len(genes)} DEGs by adjusted p-value", y=1.01)
    grid.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(grid.figure)


def gsea_bars(table: pd.DataFrame, out: Path, title: str, top_n: int = 10) -> None:
    """Bar chart of the most up- and down-regulated gene sets by NES."""
    t = table.copy()
    t["NES"] = pd.to_numeric(t["NES"], errors="coerce")
    t["FDR q-val"] = pd.to_numeric(t["FDR q-val"], errors="coerce")
    t = t.dropna(subset=["NES"])
    sel = pd.concat([t.nlargest(top_n, "NES"), t.nsmallest(top_n, "NES")]).drop_duplicates("Term")
    sel = sel.sort_values("NES")
    if sel.empty:
        return
    fig, ax = plt.subplots(figsize=(8, max(3, 0.32 * len(sel))))
    colors = [UP if n > 0 else DOWN for n in sel["NES"]]
    alphas = [1.0 if q < 0.25 else 0.35 for q in sel["FDR q-val"]]
    for y, (nes, c, a) in enumerate(zip(sel["NES"], colors, alphas)):
        ax.barh(y, nes, color=c, alpha=a)
    ax.set_yticks(range(len(sel)))
    ax.set_yticklabels([str(term)[:60] for term in sel["Term"]], fontsize=8)
    ax.axvline(0, color="black", lw=0.6)
    ax.set_xlabel("Normalized enrichment score (NES)\nfaded bars: FDR q >= 0.25")
    ax.set_title(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)