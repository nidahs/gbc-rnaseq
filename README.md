# Gallbladder Cancer vs. Adjacent Tissue: Bulk RNA-seq Analysis

Shadin Ahmed · Georgetown University

## 1. About this project

Which genes change when gallbladder tissue becomes cancer? To answer this, I compared gallbladder cancer (GBC) with normal tissue next to the tumor (adjacent tissue) from the same patients, using public data from Gao et al. (2025). I then checked whether my results agree with what the authors reported.

The work has two stages:

1. **Reads to counts, on SDSC Expanse:** raw FASTQ files → nf-core/rnaseq → quality control (MultiQC) and a gene count table
2. **Counts to results, in Python:** differential expression (PyDESeq2), PCA, volcano plot, heatmap, GSEA, and an automated comparison with the paper

## 2. Data

| | |
|---|---|
| GEO | [GSE276931](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276931) |
| SRA project | PRJNA1159763 |
| Sequencing | Human, Illumina NovaSeq 6000, paired-end bulk RNA-seq |
| Full study | 12 samples: 7 tumor (GBC) and 5 adjacent (AT) |

Out of the 12 samples, I chose the **3 patients who have both a tumor and an adjacent sample**. Using matched pairs means each tumor is compared with normal tissue from the same person.

| Patient | Tumor | Adjacent |
|---|---|---|
| P1 | GBC-1 (SRR30633527) | AT-1 (SRR30633532) |
| P3 | GBC-3 (SRR30633525) | AT-3 (SRR30633531) |
| P4 | GBC-4 (SRR30633524) | AT-4 (SRR30633530) |

GBC-2 has no matching AT-2, so it was left out. GEO does not say which samples come from the same patient, so I paired them by number.

**A labeling problem in GEO:** each sample's "tissue" field says the opposite of its name (GBC samples are listed as "adjacent," AT samples as "cancer"). I went with the names. They match the paper's 7 tumor / 5 adjacent split, the GBC samples have the high epithelial gene expression expected of this cancer, and the paper's 7 validated genes come out higher in GBC. Trusting the "tissue" field instead would flip every result.

## 3. From reads to counts (SDSC Expanse)

| | |
|---|---|
| Pipeline | nf-core/rnaseq v3.22.1 (Nextflow v25.04.8, Singularity containers) |
| Genome | GRCh38, GENCODE v46 annotation |
| Route | STAR alignment + Salmon quantification (`aligner: star_salmon`) |
| Output used | `data/salmon.merged.gene_counts_length_scaled.tsv` (63,140 genes × 6 samples) |

The pipeline was started with one command. Everything specific to a user or cluster is a variable:

```bash
nextflow run nf-core/rnaseq -r 3.22.1 -profile singularity \
  -c "$SLURM_CONFIG" -params-file "$PARAMS_FILE" -resume
```

- `$PARAMS_FILE`: a short YAML file with the samplesheet, output folder, genome FASTA, GTF and aligner.
- `$SLURM_CONFIG`: tells Nextflow to send each step to Slurm as its own job (`executor = 'slurm'`, your partition, and `--account=<your allocation> --nodes=1 --ntasks=1`). On Expanse, Lustre storage also needs `--constraint=lustre`.
- The command itself goes inside a small `sbatch` script. If the run stops, resubmitting it picks up from the last finished step (`-resume`).

You only need this stage to regenerate the count table. The Python analysis starts from the count table already in this repository.

### Quality control

The full MultiQC report is in [`reports/multiqc_report.html`](reports/multiqc_report.html). No sample had to be removed:

| Sample | Read pairs | Aligned (STAR) | Uniquely aligned | Duplication |
|---|---:|---:|---:|---:|
| GBC-1 | 37.0 M | 98.0% | 92.7% | 38.0% |
| AT-1 | 34.2 M | 97.6% | 93.9% | 54.5% |
| GBC-3 | 23.3 M | 97.8% | 94.6% | 30.2% |
| AT-3 | 29.7 M | 98.0% | 94.9% | 27.1% |
| GBC-4 | 30.7 M | 98.1% | 95.0% | 28.4% |
| AT-4 | 30.3 M | 96.3% | 91.8% | 30.2% |

Every sample had at least 23 million read pairs and at least 96% alignment. Ribosomal RNA was below 0.01%, GC content was 46–48%, and trimming removed only about 2% of bases. AT-1 stands out for duplication (54%); since everything else about it looked normal, I kept it.

## 4. How the analysis works

**Counts and filtering.** The script first checks that the sample names in the count table match the sample table. Salmon's counts are estimates, so they are rounded to whole numbers before DESeq2. For differential expression I kept genes with at least 10 reads in at least 3 samples, which left 19,040 of 63,140 genes. This filter never looks at which group a sample belongs to.

**Differential expression.** PyDESeq2 with the design `~ patient + condition`, which compares tumor and adjacent tissue *within* each patient so that person-to-person differences are not mistaken for tumor effects. I called a gene a DEG when padj < 0.05 and |log2 fold change| > 1 (at least a 2× change).

**PCA.** Run on **all 63,140 genes**, with nothing removed first, using log2(normalized count + 1). I deliberately did not use the DEGs: those genes were chosen *because* they differ between groups, so a PCA on them would separate the groups no matter what.

**Plots.** The volcano plot labels the 10 strongest genes on each side plus the paper's 7 genes. The heatmap shows the 50 DEGs with the smallest padj, with each gene scaled to a z-score.

**Pathways.**
- *GSEA:* every gene is ranked by its PyDESeq2 Wald statistic (no significance cutoff), keeping the strongest entry when a gene symbol repeats. Gene sets: MSigDB Hallmark 2020; 1,000 permutations, seed 42, set sizes 15–500. Sets with FDR q < 0.25 count as enriched.
- *ORA:* the significant up and down genes are tested separately against GO Biological Process 2023 and KEGG 2021, which mirrors the paper's GO/KEGG analysis.

**Comparison with the paper (`compare.py`).** On every run, the code recounts my DEGs at the paper's own cutoff (unadjusted P < 0.05) and looks up each of the paper's 7 qRT-PCR genes in my results.

## 5. Repository contents

```text
gbc-rnaseq/
├── README.md
├── requirements.txt                        # packages to install
├── requirements-lock.txt                   # exact versions I used
├── analysis/
│   └── config.yaml                         # every setting for the analysis
├── data/
│   └── salmon.merged.gene_counts_length_scaled.tsv
├── metadata/
│   ├── samples.csv                         # my sample table
│   ├── geo_samples.txt                     # original GEO records
│   └── sra_runinfo.csv                     # original SRA records
├── reports/
│   └── multiqc_report.html
├── gbc_analysis/
│   ├── pipeline.py                         # the file you run
│   ├── config.py                           # reads and checks config.yaml
│   ├── data.py                             # loads and filters counts
│   ├── de.py                               # PyDESeq2
│   ├── plots.py                            # PCA, volcano, heatmap, GSEA plots
│   ├── enrichment.py                       # GSEA and ORA
│   └── compare.py                          # comparison with the paper
└── analysis_results/
    ├── figures/
    │   ├── pca.png
    │   ├── volcano.png
    │   ├── heatmap_top_degs.png
    │   └── gsea_MSigDB_Hallmark_2020.png
    └── tables/
        ├── de_results_all.csv              # every gene
        ├── de_results_significant.csv      # DEGs only
        ├── normalized_counts.csv
        ├── vst_counts.csv
        ├── pca_coordinates.csv
        ├── gsea_MSigDB_Hallmark_2020.csv
        ├── ora_*.csv                       # GO and KEGG over-representation
        ├── comparison_deg_counts.csv       # DEG counts vs. the paper
        └── comparison_paper_genes.csv      # the paper's 7 genes in my results
```

## 6. Running the analysis

Set up a Python environment once:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Then, from the main project folder:

```bash
python -m gbc_analysis.pipeline
```

That runs every step and writes the figures and tables above. The `-m` is needed so Python treats `gbc_analysis` as a package and can find the other files. GSEA and ORA download gene sets from Enrichr, so stay online while it runs. Versions I used: Python 3.14.5, PyDESeq2 0.6.0, gseapy 1.3.2 (full list in `requirements-lock.txt`).

## 7. Using your own data

Nothing is hard-coded in the Python files. File paths, column names, group names, cutoffs, colors and gene sets all come from `config.yaml`, so you only ever edit a copy of that file. If a setting name is misspelled, a file is missing, or a column isn't in your table, the run stops and says what to fix.

| Setting | What to set it to |
|---|---|
| `counts`, `metadata` | Your count table (genes × samples) and sample table (one row per sample) |
| `sample_column`, `condition_column` | The metadata columns with sample IDs and groups |
| `reference`, `treatment` | The baseline group and the group compared against it |
| `pair_column`, `design` | Paired: the pairing column and `"~ <pair> + <condition>"`. Unpaired: `null` and `"~ <condition>"` |
| `organism`, `gsea_gene_sets`, `ora_gene_sets` | Your species and matching gene-set libraries (or `run_enrichment: false`) |
| `pca_all_genes` | `true` for PCA on every gene, `false` for filtered genes only |
| `paper:` | Another study's DEG counts, cutoff and genes to compare against (leave empty to skip) |
| `outdir` | A separate output folder for each experiment |

Then run:

```bash
python -m gbc_analysis.pipeline --config my_config.yaml
```

I used and tested the paired design on the real data. The unpaired setup has only been checked on simulated data.

## 8. Results

### PCA

![PCA](analysis_results/figures/pca.png)

On PC1 (40.5% of the variation), every tumor falls to the right of every adjacent sample, so tumor vs. adjacent is the largest signal in the data. The adjacent samples sit close together; the tumors do not. GBC-1 is far from everything else, while GBC-3 and GBC-4 lie much nearer to normal tissue. PC2 (22.6%) mostly pulls patient P1 (AT-1 and GBC-1) away from the other two patients, a clear sign of person-to-person differences and the reason the model includes `patient`.

### Differentially expressed genes

**1,450 DEGs: 806 up and 644 down in tumor** (padj < 0.05, |log2FC| > 1).

![Volcano plot](analysis_results/figures/volcano.png)

The strongest increases (PIGR, ELF3, SLC44A4, MUC13, AGR2, KRT19) are epithelial genes, which makes sense for a cancer that grows from the gallbladder's epithelial lining. The strongest decreases (IL6, PTX3, CCN5, CD300E, MEDAG) are connective-tissue and inflammatory genes, which are more abundant in the surrounding normal tissue.

![Heatmap](analysis_results/figures/heatmap_top_degs.png)

Every one of the 50 most significant genes is higher in tumor, and clustering separates the three tumors from the three adjacent samples without being told which is which.

### GSEA

![GSEA Hallmark](analysis_results/figures/gsea_MSigDB_Hallmark_2020.png)

All 20 Hallmark sets in the plot (10 up, 10 down) pass FDR q < 0.25.
- **Higher in tumor:** cell division (G2-M checkpoint, E2F targets), estrogen response and glycolysis.
- **Higher in adjacent tissue:** epithelial–mesenchymal transition, TNF-α/NF-κB, inflammatory response, IL-6/JAK/STAT3, interferon-γ, hypoxia, adipogenesis and myogenesis, which reflects the connective tissue, immune cells, fat and muscle of the normal gallbladder wall.

## 9. Comparison with Gao et al. (2025)

| | Gao et al. 2025 | This project |
|---|---|---|
| Samples | 7 tumor, 5 adjacent (unpaired) | 3 matched pairs |
| Read processing | HISAT2 + HTSeq, hg38 | STAR + Salmon, GRCh38 / GENCODE v46 |
| Differential expression | DESeq2 (R) | PyDESeq2 (Python) |
| Pathways | GO and KEGG (KOBAS) | GSEA (Hallmark) + GO/KEGG ORA |
| DEGs, my cutoff (padj < 0.05) | – | 1,450 (806 up, 644 down) |
| DEGs, paper's cutoff (P < 0.05) | 1,938 (876 up, 1,062 down) | 2,997 (1,442 up, 1,555 down) |

Under the same cutoff, both analyses find more genes going down than up. I find more in total, most likely because pairing removes differences between patients, and because an uncorrected P < 0.05 across ~19,000 genes lets in a share of chance hits.

**The paper's 7 qRT-PCR genes** all point the same way in my data (higher in tumor), but only NEK2 reaches significance:

| Gene | log2FC | padj | Significant here? |
|---|---:|---:|---|
| NEK2 | 3.35 | 0.032 | Yes |
| CDCA3 | 1.88 | 0.14 | No |
| KIF14 | 1.83 | 0.29 | No |
| CENPF | 1.55 | 0.24 | No |
| KIF18A | 1.41 | 0.54 | No |
| NUF2 | 1.12 | 0.62 | No |
| CDK1 | 0.93 | 0.50 | No |

These are cell-division genes, and the cell-division pathways (G2-M checkpoint, E2F targets) *are* significant in GSEA. So "not significant" here means there isn't enough evidence with three pairs, not that the genes don't go up.

**Can the paper be trusted?** The main finding, that cell-division genes rise in gallbladder cancer, reproduces from the raw reads even with different software, a different genome version and a stricter cutoff. The gene-by-gene results and the proposed mechanism need more samples and independent confirmation.

## 10. Caveats

- **Three pairs is a small study.** Moderate changes are hard to detect, and PyDESeq2 warns that the paired design leaves little information for estimating variability.
- **The cutoffs differ.** My padj corrects for testing thousands of genes; the paper's unadjusted P does not.
- **The processing differs.** Aligner, quantifier and genome version all changed, which affects which genes are detected and how they are counted.
- **Labels and pairs are inferred.** Tumor/adjacent comes from the sample names (the GEO tissue field is swapped), and the pairing comes from the sample numbers.
- **Tumors vary.** GBC-1 is much more extreme than GBC-4, so moderate changes differ from patient to patient.
- **Bulk tissue mixes cell types.** Some differences reflect which cells are present rather than changes inside cells. This is also why EMT is higher in adjacent tissue. It doesn't contradict the paper's extracellular-matrix finding, which came from lab experiments on NUF2 and NEK2 that sequencing data can't test.
- **AT-1's duplication is high.** Its other quality metrics are normal, but a technical effect can't be ruled out entirely.

## 11. References

- Gao M, Ye P, Zhang Y, Guo Y, Xu J. NUF2 and NEK2 promote malignant progression of gallbladder cancer by remodeling the extracellular matrix. *Carcinogenesis*. 2025;46(2):bgaf019. [doi:10.1093/carcin/bgaf019](https://doi.org/10.1093/carcin/bgaf019)
- Ewels PA, et al. The nf-core framework for community-curated bioinformatics pipelines. *Nat Biotechnol*. 2020;38:276–278. [doi:10.1038/s41587-020-0439-x](https://doi.org/10.1038/s41587-020-0439-x)
- Muzellec B, et al. PyDESeq2: a Python package for bulk RNA-seq differential expression analysis. *Bioinformatics*. 2023;39(9):btad547. [doi:10.1093/bioinformatics/btad547](https://doi.org/10.1093/bioinformatics/btad547)
- Fang Z, Liu X, Peltz G. GSEApy: a comprehensive package for performing gene set enrichment analysis in Python. *Bioinformatics*. 2023;39(1):btac757. [doi:10.1093/bioinformatics/btac757](https://doi.org/10.1093/bioinformatics/btac757)
- Liberzon A, et al. The Molecular Signatures Database hallmark gene set collection. *Cell Syst*. 2015;1(6):417–425. [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004)
- [GEO GSE276931](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276931) · [nf-core/rnaseq 3.22.1](https://nf-co.re/rnaseq/3.22.1/)

## 12. Acknowledgements

Thank you to Dr. Markus Hoffmann of Georgetown University for his course instruction and guidance in this project. Data from Gao et al. (2025), GEO GSE276931. Computing on SDSC Expanse (allocation gtw111). AI assistance used for code explanations and code debugging. Analysis was run locally by myself.
