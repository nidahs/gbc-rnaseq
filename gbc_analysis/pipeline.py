""""Run the whole downstream analysis, using only the settings in the config."""
from __future__ import annotations   # lets us write types like "int | None"

import argparse                      # reads options typed after the command
from pathlib import Path             # to check that the config file exists

import matplotlib                    # the plotting library

matplotlib.use("Agg")  # write figures to files; no pop-up windows

from . import compare                        # comparison with the paper
from . import plots                          # our plotting functions (step 5)
from .config import AnalysisConfig           # our settings class (step 2)
from .data import ExpressionData             # loading counts + metadata (step 3)
from .de import DifferentialExpression       # DESeq2 (step 4)


def run(cfg: AnalysisConfig) -> None:
    """Load data, run DESeq2, make plots, run enrichment. Saves everything to cfg.outdir."""
    # ---- output folders ----
    out = cfg.outdir                                  # e.g. analysis_results/
    figs = out / "figures"                            # all .png files go here
    tables = out / "tables"                           # all .csv files go here
    figs.mkdir(parents=True, exist_ok=True)           # make the folders (no error if they exist)
    tables.mkdir(parents=True, exist_ok=True)

    # ---- 1. load and filter ----
    print("1/4 Loading data")
    all_data = ExpressionData.from_files(cfg.counts, cfg.metadata,
                                         cfg.sample_column, cfg.condition_column)
    n_before = all_data.counts.shape[1]                               # genes before filtering
    data = all_data.filter_low_counts(cfg.min_count, cfg.min_samples) # drop barely-expressed genes
    print(f"  kept {data.counts.shape[1]} of {n_before} genes "
          f"(>= {cfg.min_count} reads in >= {cfg.min_samples} samples)")
    print(data.summary())                                             # samples per group

    # ---- 2. differential expression ----
    print(f"2/4 Differential expression: {cfg.design}, {cfg.treatment} vs {cfg.reference}")
    de = DifferentialExpression(data, cfg.design, cfg.condition_column,
                                cfg.reference, cfg.treatment, cfg.n_cpus)
    results = de.run()                                        # one row per gene
    sig = de.significant(cfg.padj_cutoff, cfg.lfc_cutoff)     # only the significant genes

    # save the tables
    results.to_csv(tables / "de_results_all.csv")
    sig.to_csv(tables / "de_results_significant.csv")
    de.normalized.T.to_csv(tables / "normalized_counts.csv")  # .T = genes as rows
    de.vst.T.to_csv(tables / "vst_counts.csv")

    # print how many genes went up and down
    counts = de.count_degs(cfg.lfc_cutoff, padj_cutoff=cfg.padj_cutoff)
    print(f"  {counts['total']} significant genes: {counts['up']} up, {counts['down']} down "
          f"(padj < {cfg.padj_cutoff}, |log2FC| > {cfg.lfc_cutoff})")

    # compare with the original paper (only if the "paper:" section is filled in)
    if cfg.paper.validated_up_genes or cfg.paper.n_degs:
        counts_table = compare.deg_counts(de, cfg.paper, cfg.padj_cutoff, cfg.lfc_cutoff)
        genes_table = compare.paper_genes(results, cfg.paper.validated_up_genes, cfg.padj_cutoff)
        counts_table.to_csv(tables / "comparison_deg_counts.csv", index=False)
        genes_table.to_csv(tables / "comparison_paper_genes.csv", index=False)
        paper_cut = counts_table.loc[1]                      # row 2: ours at the paper's cutoff
        print(f"  at the paper's cutoff: {paper_cut['total']} genes "
              f"({paper_cut['up']} up, {paper_cut['down']} down); paper: {cfg.paper.n_degs}")
        if len(genes_table) > 0:
            print("  " + compare.summary(genes_table))

    # ---- 3. plots ----
    print("3/4 Plots")
    # "up" genes are higher in the treatment group, so they get its color;
    # if no color is set in the config, use the defaults from plots.py
    up_color = cfg.group_colors.get(cfg.treatment, plots.UP)
    down_color = cfg.group_colors.get(cfg.reference, plots.DOWN)

    # PCA: on ALL genes (no filtering) or only the filtered genes, set in config.yaml
    if cfg.pca_all_genes:
        pca_input = de.log_normalized(all_data.counts)        # every gene, log2(normalized + 1)
        pca_values = "log2 Normalized Counts"
    else:
        pca_input = de.vst                                    # filtered genes, VST
        pca_values = "VST"
    pcs = plots.pca(pca_input, data.metadata, cfg.condition_column, cfg.pca_top_genes,
                    figs / "pca.png", cfg.group_colors, cfg.label_column, cfg.pair_column,
                    pca_values)
    # also save the coordinates so the numbers can be checked
    pcs.to_csv(tables / "pca_coordinates.csv")

    # volcano: the title is built from the group names in the config
    volcano_title = (f"Differential Expression: {plots.nice_name(cfg.treatment)} vs. "
                     f"{plots.nice_name(cfg.reference)}")
    plots.volcano(results, cfg.padj_cutoff, cfg.lfc_cutoff, cfg.label_genes,
                  figs / "volcano.png", volcano_title,
                  cfg.volcano_top_genes, up_color, down_color)

    # heatmap of the top DEGs
    plots.heatmap(de.vst, sig, data.metadata, cfg.condition_column,
                  cfg.heatmap_top_genes, figs / "heatmap_top_degs.png",
                  cfg.label_column, cfg.pair_column)

    # ---- 4. pathway enrichment ----
    print("4/4 Enrichment")
    if not cfg.run_enrichment:                      # can be turned off in config.yaml
        print("  skipped (run_enrichment: false)")
        print(f"Done. Results in {out}/")
        return

    from . import enrichment  # imported here so gseapy is only needed when enrichment is on

    # GSEA: one table + one bar plot per gene-set library in the config
    for gs in cfg.gsea_gene_sets:
        table = enrichment.gsea(results, gs, out / "gsea" / gs, cfg.gsea_permutations,
                                cfg.gsea_min_size, cfg.gsea_max_size, cfg.seed, cfg.n_cpus)
        if table is None:                           # failed (e.g. no internet): skip it
            continue
        table.to_csv(tables / f"gsea_{gs}.csv", index=False)
        plots.gsea_bars(table, figs / f"gsea_{gs}.png",
                        f"Gene Set Enrichment Analysis: {plots.nice_name(gs)}",
                        up_color=up_color, down_color=down_color,
                        subtitle=f"Positive NES = Higher in {plots.nice_name(cfg.treatment)}")

    # ORA: run separately on the up-regulated and down-regulated genes
    up_genes = sig[sig["log2FoldChange"] > 0]
    down_genes = sig[sig["log2FoldChange"] < 0]
    for direction, genes in [("up", up_genes), ("down", down_genes)]:
        symbols = sorted(set(genes["gene_name"].dropna()))      # unique gene symbols
        for gs in cfg.ora_gene_sets:
            table = enrichment.ora(symbols, gs, cfg.organism,
                                   out / "ora" / f"{direction}_{gs}")
            if table is not None:
                table.to_csv(tables / f"ora_{direction}_{gs}.csv", index=False)

    print(f"Done. Results in {out}/")


def main() -> None:
    """Command line: python -m gbc_analysis.pipeline --config my_config.yaml"""
    parser = argparse.ArgumentParser(
        description="Downstream RNA-seq analysis (DESeq2, PCA, volcano plot, heatmap, GSEA). "
                    "All settings come from a YAML file.")
    parser.add_argument("--config", default="analysis/config.yaml",
                        help="YAML settings file (default: analysis/config.yaml)")
    args = parser.parse_args()                    # read what the user typed

    # stop early with a short, clear message if the config file isn't there
    if not Path(args.config).exists():
        parser.error(f"config file not found: {args.config}\n"
                     f"(looked in {Path.cwd()}; run this from the repository root "
                     f"or give the full path)")

    run(AnalysisConfig.from_yaml(args.config))   # load the settings and run everything


# only run main() when this file is started from the command line (not when imported)
if __name__ == "__main__":
    main()