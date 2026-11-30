"""Figures: PCA, volcano plot, heatmap of top DEGs, GSEA bar chart."""

from __future__ import annotations        #allows types like "str | None"

from pathlib import Path                   #file paths

import matplotlib.pyplot as plt            #drawing plots
import numpy as np                         #math on arrays
import pandas as pd                        #tables
import seaborn as sns                      #heatmap and color palettes
from adjustText import adjust_text         #moves gene labels so they don't overlap
from sklearn.decomposition import PCA      #principal component analysis

#fallback colors for "up", "down" and "not significant"; the pipeline
#normally replaces up/down with the group colors from config.yaml
UP, DOWN, NS = "#C0392B", "#2E86C1", "#B3B3B3"


def nice_name(name: str) -> str:
    """Tidy a name for figure titles: "tumor" -> "Tumor",
    "MSigDB_Hallmark_2020" -> "MSigDB Hallmark 2020" (other letters unchanged,
    so names like "KO" stay as they are)."""
    name = str(name).replace("_", " ")     # underscores become spaces
    return name[:1].upper() + name[1:]     # capitalize only the first letter


def _label(metadata: pd.DataFrame, sample: str, label_column: str | None) -> str:
    """Name to show for a sample: from the label column if set, else its ID."""
    if label_column and label_column in metadata.columns:
        return metadata.loc[sample, label_column]
    return sample


def _group_colors(levels: list[str], colors: dict[str, str] | None) -> dict[str, str]:
    """Pick a color for each group: from config.yaml, else a default palette."""
    colors = colors or {}                          # None -> empty dictionary
    palette = sns.color_palette("tab10")           # 10 default colors
    # for each group: its configured color, or the next default color
    return {level: colors.get(level, palette[i % 10]) for i, level in enumerate(levels)}


def pca(vst: pd.DataFrame, metadata: pd.DataFrame, condition_column: str,
        top_n: int | None, out: Path, colors: dict[str, str] | None = None,
        label_column: str | None = None, pair_column: str | None = None,
        values: str = "VST") -> pd.DataFrame:
    """PCA plot of the samples. Uses the top_n most variable genes, or all if None.
        values: what the numbers are, shown in the title (e.g. "VST", "log2 Normalized Counts").
    """
    # rank genes by how much they vary across samples, most variable first
    genes = vst.var(axis=0).sort_values(ascending=False).index
    top = genes if top_n is None else genes[:top_n]

    # center each gene (subtract its mean), then find the 2 main axes of variation
    model = PCA(n_components=2)
    coords = model.fit_transform(vst[top] - vst[top].mean(axis=0))
    var = model.explained_variance_ratio_ * 100    # % of variation per axis

    # table of each sample's position, plus its group (and pair, if paired)
    pcs = pd.DataFrame(coords, index=vst.index, columns=["PC1", "PC2"])
    pcs[condition_column] = metadata.loc[pcs.index, condition_column]
    paired = pair_column is not None and pair_column in metadata.columns
    if paired:
        pcs[pair_column] = metadata.loc[pcs.index, pair_column]

    # colors for the groups, and one marker shape per pair (circle, square, ...)
    levels = sorted(pcs[condition_column].unique())
    group_color = _group_colors(levels, colors)
    pairs = sorted(pcs[pair_column].unique()) if paired else []
    markers = {p: "osD^vP*X"[i % 8] for i, p in enumerate(pairs)}

    fig, ax = plt.subplots(figsize=(6, 5))
    # draw each sample as a point, with its name next to it
    for level in levels:
        sub = pcs[pcs[condition_column] == level]
        for sample, row in sub.iterrows():
            ax.scatter(row.PC1, row.PC2, s=90, color=group_color[level],
                       marker=markers.get(row[pair_column], "o") if paired else "o",
                       edgecolor="black", linewidth=0.5,
                       label=nice_name(level) if sample == sub.index[0] else None)  # one legend entry per group
            ax.annotate(_label(metadata, sample, label_column), (row.PC1, row.PC2),
                        xytext=(5, 5), textcoords="offset points", fontsize=8)
    # dashed line between the two samples of each pair
    if paired:
        for _, sub in pcs.groupby(pair_column):
            if len(sub) == 2:
                ax.plot(sub.PC1, sub.PC2, color="grey", lw=0.8, ls="--", zorder=0)

    # axis labels show how much variation each axis explains
    ax.set_xlabel(f"PC1 ({var[0]:.1f}% Variance)")
    ax.set_ylabel(f"PC2 ({var[1]:.1f}% Variance)")
    # title, with a second line saying which genes were used
    genes_used = (f"All {len(top):,} Genes" if top_n is None
                  else f"Top {len(top):,} Most Variable Genes")
    ax.set_title(f"Principal Component Analysis\n{genes_used} ({values})", fontsize=11)
    ax.legend(title=nice_name(condition_column), frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=200)                       # save as an image file
    plt.close(fig)                                  # free the memory

    # keep the % variance with the table so other code can report it
    pcs.attrs["explained_variance"] = var
    return pcs


def volcano(results: pd.DataFrame, padj_cutoff: float, lfc_cutoff: float,
            label_genes: list[str], out: Path, title: str, top_n: int = 10,
            up_color: str = UP, down_color: str = DOWN) -> None:
    """Volcano plot: fold change (x) against significance (y) for every gene."""
    r = results.dropna(subset=["padj"]).copy()      # skip genes without a padj
    # y-axis value: -log10(padj), so more significant = higher;
    # clip avoids log10(0) = infinity for extremely small padj
    r["neglog10"] = -np.log10(r["padj"].clip(lower=1e-300))
    # True for genes passing both thresholds
    sig = (r["padj"] < padj_cutoff) & (r["log2FoldChange"].abs() > lfc_cutoff)
    # point colors: up color, down color, or grey if not significant
    colors = np.where(sig & (r["log2FoldChange"] > 0), up_color,
                      np.where(sig, down_color, NS))

    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    ax.scatter(r["log2FoldChange"], r["neglog10"], c=colors, s=6, alpha=0.6,
               linewidths=0, rasterized=True)
    # dashed lines at the cutoffs
    ax.axhline(-np.log10(padj_cutoff), color="black", lw=0.6, ls="--")
    for x in (-lfc_cutoff, lfc_cutoff):
        ax.axvline(x, color="black", lw=0.6, ls="--")

    # genes of interest from config.yaml: circled, with bold labels stacked
    # above the points (each a bit higher than the last) so they don't overlap
    hits = r[r["gene_name"].isin(label_genes)]
    ax.scatter(hits["log2FoldChange"], hits["neglog10"], s=30,
               facecolor="none", edgecolor="black", linewidth=0.8)
    for i, (_, row) in enumerate(hits.sort_values("log2FoldChange").iterrows()):
        ax.annotate(row["gene_name"], (row["log2FoldChange"], row["neglog10"]),
                    xytext=(-40 + 18 * i, 25 + 13 * i), textcoords="offset points",
                    fontsize=8, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color="black", lw=0.5))

    # also label the top_n most significant up and down genes
    # (skipping the genes of interest, which already have labels)
    sig_r = r[sig & ~r["gene_name"].isin(label_genes)]
    top = pd.concat([sig_r[sig_r["log2FoldChange"] > 0].nsmallest(top_n, "padj"),
                     sig_r[sig_r["log2FoldChange"] < 0].nsmallest(top_n, "padj")])
    texts = [ax.text(row["log2FoldChange"], row["neglog10"], row["gene_name"], fontsize=7)
             for _, row in top.iterrows()]
    if texts:
        # nudge the labels apart, with a thin line back to each point
        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color="grey", lw=0.5))

    # title with the number of up and down genes
    n_up = int((sig & (r["log2FoldChange"] > 0)).sum())
    n_down = int((sig & (r["log2FoldChange"] < 0)).sum())
    ax.set_title(f"{title}\n{n_up:,} Up, {n_down:,} Down "
                 f"(padj < {padj_cutoff}, |log₂FC| > {lfc_cutoff:g})", fontsize=11)
    ax.set_xlabel("log₂ Fold Change")
    ax.set_ylabel("−log₁₀ Adjusted P-value")
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)


def heatmap(vst: pd.DataFrame, significant: pd.DataFrame, metadata: pd.DataFrame,
            condition_column: str, top_n: int, out: Path,
            label_column: str | None = None, pair_column: str | None = None) -> None:
    """Heatmap of the top DEGs (rows) across samples (columns)."""
    # the top_n genes with the smallest padj
    genes = significant.sort_values("padj").index[:top_n]
    if len(genes) < 2:
        print("  Fewer than 2 significant genes: skipping heatmap")
        return

    # sample order: by group, then by pair (if paired)
    sort_by = [condition_column]
    if pair_column and pair_column in metadata.columns:
        sort_by.append(pair_column)
    order = metadata.sort_values(sort_by).index

    # genes as rows, samples as columns, with readable names
    mat = vst.loc[order, genes].T
    mat.index = significant.loc[genes, "gene_name"].values
    mat.columns = [_label(metadata, s, label_column) for s in order]

    # z_score=0 scales each gene (row) to mean 0, sd 1, so genes with very
    # different expression levels can be compared; clustermap also groups
    # similar genes and similar samples together (the trees on the edges)
    grid = sns.clustermap(mat, z_score=0, cmap="RdBu_r", center=0, vmin=-2, vmax=2,
                          col_cluster=True, row_cluster=True,
                          yticklabels=len(genes) <= 60,          # show gene names if not too many
                          figsize=(7, max(6, len(genes) * 0.18)),
                          cbar_kws={"label": "Z-score"})
    grid.figure.suptitle(f"Top {len(genes)} Differentially Expressed Genes\n"
                         f"(Ranked by Adjusted P-value)", y=1.03)
    grid.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(grid.figure)

def gsea_bars(table: pd.DataFrame, out: Path, title: str, top_n: int = 10,
              up_color: str = UP, down_color: str = DOWN, subtitle: str = "") -> None:
    """Bar chart of the top_n most up- and down-regulated gene sets from GSEA."""
    t = table.copy()
    # make sure the score columns are numbers
    t["NES"] = pd.to_numeric(t["NES"], errors="coerce")
    t["FDR q-val"] = pd.to_numeric(t["FDR q-val"], errors="coerce")
    t = t.dropna(subset=["NES"])

    # highest and lowest NES, sorted so the plot reads from bottom to top
    sel = pd.concat([t.nlargest(top_n, "NES"), t.nsmallest(top_n, "NES")]).drop_duplicates("Term")
    sel = sel.sort_values("NES")
    if sel.empty:
        return

    fig, ax = plt.subplots(figsize=(8, max(3, 0.32 * len(sel))))
    # up color for positive NES, down color for negative
    colors = [up_color if n > 0 else down_color for n in sel["NES"]]
    # faded bars for sets that are not significant (FDR q >= 0.25, the GSEA convention)
    alphas = [1.0 if q < 0.25 else 0.35 for q in sel["FDR q-val"]]
    for y, (nes, c, a) in enumerate(zip(sel["NES"], colors, alphas)):
        ax.barh(y, nes, color=c, alpha=a)
    ax.set_yticks(range(len(sel)))
    ax.set_yticklabels([str(term)[:60] for term in sel["Term"]], fontsize=8)  # cut long names
    ax.axvline(0, color="black", lw=0.6)
    ax.set_xlabel("Normalized Enrichment Score (NES)\nFaded Bars: FDR q ≥ 0.25")
    # optional second line, e.g. "Positive NES = Higher in Tumor"
    ax.set_title(f"{title}\n{subtitle}" if subtitle else title, fontsize=11)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)