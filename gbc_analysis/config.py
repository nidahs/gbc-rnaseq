"""Load analysis settings from a YAML file into a typed object."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import yaml


@dataclass
class PaperResults:
    """Numbers reported by the original study, used for comparison."""
    citation: str = ""
    validated_up_genes: list[str] = field(default_factory=list)
    n_degs: int | None = None
    n_up: int | None = None
    n_down: int | None = None
    pvalue_cutoff: float = 0.05
    lfc_cutoff: float = 1.0


@dataclass
class AnalysisConfig:
    """All user-settable parameters of the analysis (see analysis/config.yaml)."""
    counts: Path
    metadata: Path
    outdir: Path
    design: str = "~ condition"
    condition_column: str = "condition"
    reference: str = "control"
    treatment: str = "treated"
    min_count: int = 10
    min_samples: int = 3
    padj_cutoff: float = 0.05
    lfc_cutoff: float = 1.0
    pca_top_genes: int | None = 500
    heatmap_top_genes: int = 50
    label_genes: list[str] = field(default_factory=list)
    run_enrichment: bool = True
    gsea_gene_sets: list[str] = field(default_factory=list)
    ora_gene_sets: list[str] = field(default_factory=list)
    gsea_permutations: int = 1000
    seed: int = 42
    n_cpus: int = 4
    paper: PaperResults = field(default_factory=PaperResults)

    @classmethod
    def from_yaml(cls, path: str | Path) -> "AnalysisConfig":
        with open(path) as fh:
            raw = yaml.safe_load(fh)
        known = set(cls.__dataclass_fields__)
        unknown = set(raw) - known
        if unknown:
            raise ValueError(f"Unknown setting(s) in {path}: {sorted(unknown)}")
        raw["paper"] = PaperResults(**raw.get("paper", {}))
        for key in ("counts", "metadata", "outdir"):
            raw[key] = Path(raw[key])
        return cls(**raw)