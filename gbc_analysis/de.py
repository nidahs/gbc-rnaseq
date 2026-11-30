"""Differential expression with PyDESeq2 (the Python version of DESeq2)."""

from __future__ import annotations        # allows types like "str | None"

import numpy as np
import pandas as pd                        # tables
from pydeseq2.dds import DeseqDataSet      # fits the DESeq2 model
from pydeseq2.default_inference import DefaultInference   # controls CPU use
from pydeseq2.ds import DeseqStats         # runs the statistical test

from .data import ExpressionData           # our class from data.py


class DifferentialExpression:
    """Find genes that differ between two groups using DESeq2.

    DESeq2 in four steps:
      1. size factors correct for different sequencing depth per sample
      2. each gene gets a negative binomial model (fits count data well)
      3. each gene's variability is pulled toward a trend shared by all
         genes, which makes small studies (like n = 3) workable
      4. a Wald test gives a p-value per gene; Benjamini-Hochberg turns
         these into padj (adjusted for testing thousands of genes)
    With a paired design such as "~ patient + condition", the pair term
    removes differences between people, so each tumor is compared with
    tissue from the same patient.
    """

    def __init__(self, data: ExpressionData, design: str, condition_column: str,
                 reference: str, treatment: str, n_cpus: int = 4):
        # store the inputs so the other methods can use them
        self.data = data                          # counts + sample sheet
        self.design = design                      # e.g. "~ patient + condition"
        self.condition_column = condition_column  # column with the groups
        self.reference = reference                # baseline group
        self.treatment = treatment                # group compared to the baseline
        self.inference = DefaultInference(n_cpus=n_cpus)   # how many CPU cores to use

        # results start empty and are filled in by run()
        self.dds: DeseqDataSet | None = None      # the fitted model
        self.results: pd.DataFrame | None = None  # one row per gene
        self.vst: pd.DataFrame | None = None      # transformed counts for plots
        self.normalized: pd.DataFrame | None = None  # depth-corrected counts

    def run(self) -> pd.DataFrame:
        """Fit the model, test every gene, and return the results table."""
        # check the group names from config.yaml really exist in the sample sheet
        # (catches e.g. "Tumor" vs "tumor" with a clear message)
        groups = set(self.data.metadata[self.condition_column])
        for level in (self.reference, self.treatment):
            if level not in groups:
                raise ValueError(f"'{level}' not found in column "
                                 f"'{self.condition_column}' (have {sorted(groups)})")

        # set up the DESeq2 model with our counts, sample sheet and design
        # refit_cooks=True: handles single extreme counts (outliers) the DESeq2 way
        self.dds = DeseqDataSet(counts=self.data.counts, metadata=self.data.metadata,
                                design=self.design, refit_cooks=True,
                                inference=self.inference, quiet=True)
        # run DESeq2 steps 1-3 (size factors, model fitting, variability)
        self.dds.deseq2()

        # step 4: test treatment vs reference for every gene
        # contrast reads: "in the condition column, compare tumor against adjacent"
        stats = DeseqStats(self.dds, contrast=[self.condition_column,
                                               self.treatment, self.reference],
                           inference=self.inference, quiet=True)
        stats.summary()

        # the results table: baseMean, log2FoldChange, lfcSE, stat, pvalue, padj
        res = stats.results_df.copy()
        # add gene names as the first column, so tables and plots are readable
        res.insert(0, "gene_name", self.data.gene_names.reindex(res.index).values)
        # sort so the most significant genes come first
        self.results = res.sort_values("padj")

        # save normalized counts (corrected for sequencing depth), samples x genes
        genes, samples = self.dds.var_names, self.dds.obs_names
        self.normalized = pd.DataFrame(self.dds.layers["normed_counts"],
                                       index=samples, columns=genes)

        # variance-stabilizing transform (VST): a log-like scale where highly
        # expressed genes no longer dominate; used for PCA and heatmaps only,
        # never for the statistical test
        self.dds.vst(use_design=False)
        self.vst = pd.DataFrame(self.dds.layers["vst_counts"],
                                index=samples, columns=genes)
        return self.results

    def log_normalized(self, counts: pd.DataFrame) -> pd.DataFrame:
        """log2(normalized count + 1) for any set of genes, e.g. ALL genes before filtering.

        Uses DESeq2's own size factors (one per sample, for sequencing depth).
        Since normalized = raw / size factor for every gene, dividing the raw
        totals by the normalized totals gives back each sample's size factor.
        """
        size_factors = self.data.counts.sum(axis=1) / self.normalized.sum(axis=1)
        return np.log2(counts.div(size_factors, axis=0) + 1)

    def significant(self, padj_cutoff: float, lfc_cutoff: float) -> pd.DataFrame:
        """Genes that pass BOTH thresholds (the DEGs)."""
        r = self.results
        # True for genes with small enough padj AND a big enough fold change
        mask = (r["padj"] < padj_cutoff) & (r["log2FoldChange"].abs() > lfc_cutoff)
        return r[mask]

    def count_degs(self, lfc_cutoff: float, pvalue_cutoff: float | None = None,
                   padj_cutoff: float | None = None) -> dict[str, int]:
        """Count up- and down-regulated genes, using raw p-values or padj.

        Raw p-values let us compare with papers that used them (like Gao et al.).
        """
        r = self.results
        # choose which p-value to filter on
        if pvalue_cutoff is not None:
            mask = r["pvalue"] < pvalue_cutoff
        else:
            mask = r["padj"] < padj_cutoff
        # also require a big enough fold change
        mask &= r["log2FoldChange"].abs() > lfc_cutoff
        # positive fold change = higher in the treatment group
        up = int((mask & (r["log2FoldChange"] > 0)).sum())
        down = int((mask & (r["log2FoldChange"] < 0)).sum())
        return {"total": up + down, "up": up, "down": down}