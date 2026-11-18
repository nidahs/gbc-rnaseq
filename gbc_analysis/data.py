"""Read the nf-core/rnaseq count table and the sample metadata."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass
class ExpressionData:
    """Count matrix plus the information needed to interpret it.

    counts      samples x genes, integer read counts (PyDESeq2's layout)
    metadata    one row per sample (index = sample ID)
    gene_names  gene ID -> gene symbol (e.g. ENSG00000117399.14 -> CDC20)
    """
    counts: pd.DataFrame
    metadata: pd.DataFrame
    gene_names: pd.Series

    @classmethod
    def from_files(cls, counts_path: Path, metadata_path: Path,
                   condition_column: str) -> "ExpressionData":
        table = pd.read_csv(counts_path, sep="\t")
        id_col = "gene_id" if "gene_id" in table.columns else table.columns[0]
        table = table.set_index(id_col)
        if "gene_name" in table.columns:
            gene_names = table.pop("gene_name").fillna("").astype(str)
        else:
            gene_names = pd.Series(table.index, index=table.index)
        gene_names = gene_names.where(gene_names != "", gene_names.index.to_series())

        meta = pd.read_csv(metadata_path).set_index("sample")
        if condition_column not in meta.columns:
            raise ValueError(f"metadata has no '{condition_column}' column")

        missing = [s for s in meta.index if s not in table.columns]
        if missing:
            raise ValueError(f"Samples in metadata but not in the count table: {missing}")
        extra = [c for c in table.columns if c not in meta.index]
        if extra:
            print(f"  Note: ignoring count-table columns not listed in metadata: {extra}")

        # Salmon reports estimated (fractional) counts; DESeq2 needs integers.
        counts = table[list(meta.index)].round().astype(int).T
        meta = meta.astype(str)  # treat every design variable as a category
        return cls(counts=counts, metadata=meta, gene_names=gene_names)

    def filter_low_counts(self, min_count: int, min_samples: int) -> "ExpressionData":
        """Drop genes too weakly expressed to test reliably."""
        keep = (self.counts >= min_count).sum(axis=0) >= min_samples
        return ExpressionData(self.counts.loc[:, keep], self.metadata,
                              self.gene_names[keep[keep].index])

    def summary(self) -> str:
        lines = [f"  {self.counts.shape[0]} samples x {self.counts.shape[1]} genes"]
        for col in self.metadata.columns:
            if self.metadata[col].nunique() < len(self.metadata):
                lines.append(f"  {col}: {self.metadata[col].value_counts().to_dict()}")
        return "\n".join(lines)