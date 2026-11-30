"""Read the nf-core/rnaseq count table and the sample sheet."""

from __future__ import annotations        # allows types like "str | None"

from dataclasses import dataclass          # creates the class setup code for us
from pathlib import Path                   # file paths

import pandas as pd                        # tables (DataFrames)


@dataclass
class ExpressionData:
    """The count table plus the information needed to understand it.

    counts      table with one row per sample and one column per gene
    metadata    sample sheet, one row per sample (row names = sample IDs)
    gene_names  gene ID -> gene symbol, e.g. ENSG00000117399.14 -> CDC20
    """
    counts: pd.DataFrame
    metadata: pd.DataFrame
    gene_names: pd.Series

    @classmethod
    def from_files(cls, counts_path: Path, metadata_path: Path,
                   sample_column: str, condition_column: str) -> "ExpressionData":
        """Load both files, check they match, and return an ExpressionData object."""

        # --- count table ---
        # nf-core/rnaseq tables have: gene_id, gene_name, then one column per sample
        table = pd.read_csv(counts_path, sep="\t")     # sep="\t": tab-separated file

        # use gene_id as the row names (or the first column if it has another name)
        id_col = "gene_id" if "gene_id" in table.columns else table.columns[0]
        table = table.set_index(id_col)

        # take the gene_name column out of the table so only numbers are left
        if "gene_name" in table.columns:
            gene_names = table.pop("gene_name").fillna("").astype(str)
        else:
            # no names in the file: use the gene IDs as names
            gene_names = pd.Series(table.index, index=table.index)
        # any gene with an empty name gets its ID instead
        gene_names = gene_names.where(gene_names != "", gene_names.index.to_series())

        # --- sample sheet ---
        meta = pd.read_csv(metadata_path)

        # make sure the columns named in config.yaml exist
        for col in (sample_column, condition_column):
            if col not in meta.columns:
                raise ValueError(f"metadata has no '{col}' column (has {list(meta.columns)})")

        # use the sample IDs as the row names
        meta = meta.set_index(sample_column)

        # --- check the two files match ---
        # every sample in the sheet must have a column in the count table
        missing = [s for s in meta.index if s not in table.columns]
        if missing:
            raise ValueError(f"Samples in metadata but not in the count table: {missing}")

        # count-table columns that aren't in the sheet are left out (with a note)
        extra = [c for c in table.columns if c not in meta.index]
        if extra:
            print(f"  Note: ignoring count-table columns not listed in metadata: {extra}")

        # --- prepare the counts for DESeq2 ---
        # keep only the sheet's samples, in the sheet's order;
        # round Salmon's estimated counts (e.g. 152.37) to whole numbers,
        # because DESeq2's statistics are built for whole-number counts;
        # .T flips the table to samples x genes, the layout PyDESeq2 expects
        counts = table[list(meta.index)].round().astype(int).T

        # treat every sheet value as text, so e.g. patient "1" is a group,
        # not a number with a size
        meta = meta.astype(str)

        # build and return the finished object
        return cls(counts=counts, metadata=meta, gene_names=gene_names)

    def filter_low_counts(self, min_count: int, min_samples: int) -> "ExpressionData":
        """Remove genes with too few reads to test reliably."""
        # for each gene: in how many samples does it have >= min_count reads?
        # keep it if that number is >= min_samples (True = keep, False = drop)
        keep = (self.counts >= min_count).sum(axis=0) >= min_samples

        # return a NEW object with only the kept genes (the original is unchanged)
        return ExpressionData(self.counts.loc[:, keep], self.metadata,
                              self.gene_names[keep[keep].index])

    def summary(self) -> str:
        """Short text overview, printed while the analysis runs."""
        # first line: how many samples and genes
        lines = [f"  {self.counts.shape[0]} samples x {self.counts.shape[1]} genes"]

        # then, for each sheet column that defines groups, how many samples per group
        # (columns where every sample is different, like the titles, are skipped)
        for col in self.metadata.columns:
            if self.metadata[col].nunique() < len(self.metadata):
                lines.append(f"  {col}: {self.metadata[col].value_counts().to_dict()}")

        # join the lines into one block of text
        return "\n".join(lines)