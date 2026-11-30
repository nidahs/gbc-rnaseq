"""Load analysis settings from a YAML file into a Python object."""

# lets us write types like "int | None" (a number, or nothing)
from __future__ import annotations

# dataclass writes the boring setup code for classes that just hold data
from dataclasses import dataclass, field
# Path handles file paths so they work on Mac, Windows and Linux
from pathlib import Path

# yaml reads .yaml settings files
import yaml


# @dataclass: Python creates the __init__ for us from the fields listed below
@dataclass
class PaperResults:
    """Numbers reported by the original study, used for comparison."""
    citation: str = ""                    # reference for the paper
    # genes the authors confirmed by qRT-PCR; default_factory gives each
    # object its own new empty list (a plain [] would be shared by all)
    validated_up_genes: list[str] = field(default_factory=list)
    n_degs: int | None = None             # total DEGs they reported (None = unknown)
    n_up: int | None = None               # DEGs higher in the treatment group
    n_down: int | None = None             # DEGs lower in the treatment group
    pvalue_cutoff: float = 0.05           # their p-value cutoff
    lfc_cutoff: float = 1.0               # their fold-change cutoff


@dataclass
class AnalysisConfig:
    """All settings of the analysis (explained in analysis/config.yaml).

    Each line is one setting: name, type, and a default value that is used
    only if config.yaml leaves the setting out.
    """
    # input and output (no default: the user must give these)
    counts: Path                          # gene count table
    metadata: Path                        # sample sheet
    outdir: Path                          # folder for results

    # sample sheet columns
    sample_column: str = "sample"         # column with sample IDs
    condition_column: str = "condition"   # column with the groups
    pair_column: str | None = None        # column linking pairs (None = unpaired)
    label_column: str | None = None       # column with plot names (None = use IDs)

    # experimental design
    design: str = "~ condition"           # DESeq2 formula
    reference: str = "control"            # baseline group
    treatment: str = "treated"            # group compared to the baseline

    # filtering and thresholds
    min_count: int = 10                   # reads a gene needs in a sample ...
    min_samples: int = 3                  # ... in at least this many samples
    padj_cutoff: float = 0.05             # adjusted p-value cutoff
    lfc_cutoff: float = 1.0               # |log2 fold change| cutoff

    # plots
    # dictionary of group name -> color; default_factory gives an empty one
    group_colors: dict[str, str] = field(default_factory=dict)
    pca_top_genes: int | None = 500       # genes for PCA (None = all)
    heatmap_top_genes: int = 50           # genes in the heatmap
    volcano_top_genes: int = 10           # genes labeled per direction
    label_genes: list[str] = field(default_factory=list)   # always labeled

    # enrichment
    run_enrichment: bool = True           # True = run GSEA and ORA
    organism: str = "human"               # species for Enrichr
    gsea_gene_sets: list[str] = field(default_factory=list)  # GSEA libraries
    ora_gene_sets: list[str] = field(default_factory=list)   # ORA libraries
    gsea_min_size: int = 15               # smallest gene set to test
    gsea_max_size: int = 500              # largest gene set to test
    gsea_permutations: int = 1000         # number of GSEA shuffles
    seed: int = 42                        # makes GSEA repeatable
    n_cpus: int = 4                       # CPU cores to use

    # the paper's numbers, stored in their own small object
    paper: PaperResults = field(default_factory=PaperResults)

    # @classmethod: called on the class itself, as AnalysisConfig.from_yaml(...),
    # to build a new AnalysisConfig object from a file
    @classmethod
    def from_yaml(cls, path: str | Path) -> "AnalysisConfig":
        # open the file and read it into a dictionary, e.g. {"padj_cutoff": 0.05, ...}
        with open(path) as fh:
            raw = yaml.safe_load(fh)

        # typo check: every setting in the file must be one of the fields above
        known = set(cls.__dataclass_fields__)     # names of all the fields
        unknown = set(raw) - known                # names in the file but not known
        if unknown:
            raise ValueError(f"Unknown setting(s) in {path}: {sorted(unknown)}")

        # turn the "paper:" block into a PaperResults object
        # ("or {}" handles a missing or empty paper: section)
        raw["paper"] = PaperResults(**(raw.get("paper") or {}))

        # turn the three path settings from text into Path objects
        for key in ("counts", "metadata", "outdir"):
            raw[key] = Path(raw[key])

        # stop now with a clear message if an input file doesn't exist
        for key in ("counts", "metadata"):
            if not raw[key].exists():
                raise FileNotFoundError(f"'{key}' file not found: {raw[key]} "
                                        f"(paths are relative to {Path.cwd()})")

        # build the object; ** passes each dictionary entry as a named argument
        return cls(**raw)