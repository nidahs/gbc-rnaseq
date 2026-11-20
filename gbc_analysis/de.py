"""Differential expression with PyDESeq2 (Python port of DESeq2)."""
from __future__ import annotations

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

from .data import ExpressionData


class DifferentialExpression:
    """Fit DESeq2's model and test `treatment` vs `reference`.

    DESeq2 in brief:
      1. size factors correct for different sequencing depth per sample
      2. each gene gets a negative-binomial model (counts are overdispersed)
      3. dispersions are shrunk toward a trend shared across genes, which
         stabilises estimates when there are only a few replicates
      4. a Wald test gives a p-value per gene; Benjamini-Hochberg turns
         these into padj (false discovery rate)
    With design "~ patient + condition", the patient term absorbs
    person-to-person differences, so the condition effect is estimated
    within each tumor/adjacent pair.
    """

    def __init__(self, data: ExpressionData, design: str, condition_column: str,
                 reference: str, treatment: str, n_cpus: int = 4):
        self.data = data
        self.design = design
        self.condition_column = condition_column
        self.reference = reference
        self.treatment = treatment
        self.inference = DefaultInference(n_cpus=n_cpus)
        self.dds: DeseqDataSet | None = None
        self.results: pd.DataFrame | None = None
        self.vst: pd.DataFrame | None = None
        self.normalized: pd.DataFrame | None = None

    def run(self) -> pd.DataFrame:
        groups = set(self.data.metadata[self.condition_column])
        for level in (self.reference, self.treatment):
            if level not in groups:
                raise ValueError(f"'{level}' not found in column "
                                 f"'{self.condition_column}' (have {sorted(groups)})")

        self.dds = DeseqDataSet(counts=self.data.counts, metadata=self.data.metadata,
                                design=self.design, refit_cooks=True,
                                inference=self.inference, quiet=True)
        self.dds.deseq2()

        stats = DeseqStats(self.dds, contrast=[self.condition_column,
                                               self.treatment, self.reference],
                           inference=self.inference, quiet=True)
        stats.summary()

        res = stats.results_df.copy()
        res.insert(0, "gene_name", self.data.gene_names.reindex(res.index).values)
        self.results = res.sort_values("padj")

        genes, samples = self.dds.var_names, self.dds.obs_names
        self.normalized = pd.DataFrame(self.dds.layers["normed_counts"],
                                       index=samples, columns=genes)
        # Variance-stabilizing transform: log-like scale where variance no
        # longer depends on the mean. Used for PCA and heatmaps, not testing.
        self.dds.vst(use_design=False)
        self.vst = pd.DataFrame(self.dds.layers["vst_counts"],
                                index=samples, columns=genes)
        return self.results

    def significant(self, padj_cutoff: float, lfc_cutoff: float) -> pd.DataFrame:
        r = self.results
        mask = (r["padj"] < padj_cutoff) & (r["log2FoldChange"].abs() > lfc_cutoff)
        return r[mask]

    def count_degs(self, lfc_cutoff: float, pvalue_cutoff: float | None = None,
                   padj_cutoff: float | None = None) -> dict[str, int]:
        """Count up/down genes under a given threshold (raw P or padj)."""
        r = self.results
        if pvalue_cutoff is not None:
            mask = r["pvalue"] < pvalue_cutoff
        else:
            mask = r["padj"] < padj_cutoff
        mask &= r["log2FoldChange"].abs() > lfc_cutoff
        up = int((mask & (r["log2FoldChange"] > 0)).sum())
        down = int((mask & (r["log2FoldChange"] < 0)).sum())
        return {"total": up + down, "up": up, "down": down}