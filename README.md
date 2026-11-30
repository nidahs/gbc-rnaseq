# Gallbladder Cancer vs. Adjacent Tissue: Bulk RNA-seq Analysis

This project compares gene expression in **gallbladder cancer (GBC)** with **normal
tissue next to the tumor (adjacent tissue)** from the same patients. We started from
the raw sequencing files, processed them on the **SDSC Expanse** supercomputer with the
**nf-core/rnaseq** pipeline, got a table of gene counts, and then analyzed it in
Python (DESeq2, PCA, volcano plot, heatmap, GSEA). At the end we compare our results
with the paper the data came from.

**In short:**

1. Downloaded raw reads (FASTQ files) for 3 patients (6 samples) from SRA
2. Ran nf-core/rnaseq on Expanse → quality control (MultiQC) + a gene count table
3. Ran the Python analysis on the gene counts → differentially expressed genes (DEGs), plots, GSEA
4. Compared our results with the original study

---

## 1. The question

Which genes are expressed differently in gallbladder tumors compared with the
adjacent tissue from the same patient, and do we find the same things as the
original study?

## 2. The data

| | |
|---|---|
| Dataset | GEO [GSE276931](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276931) (SRA project PRJNA1159763) |
| Paper | Gao M, Ye P, Zhang Y, Guo Y, Xu J. *Carcinogenesis* 2025;46(2):bgaf019 |
| Organism | Human |
| Sequencing | Illumina NovaSeq 6000, paired-end (2 FASTQ files per sample) |
| Full study | 12 samples: 7 tumor (GBC-1 to GBC-7), 5 adjacent (AT-1, 3, 4, 6, 7) |

### The 6 samples we used

We picked **3 patients who each have a tumor sample and an adjacent sample**. This is
called a **paired design**: each tumor is compared with tissue from the same person.

| SRA run | Sample | Condition | Patient |
|---|---|---|---|
| SRR30633527 | GBC-1 | tumor | P1 |
| SRR30633532 | AT-1 | adjacent | P1 |
| SRR30633525 | GBC-3 | tumor | P3 |
| SRR30633531 | AT-3 | adjacent | P3 |
| SRR30633524 | GBC-4 | tumor | P4 |
| SRR30633530 | AT-4 | adjacent | P4 |

This table is saved in [`metadata/samples.csv`](metadata/samples.csv).

**Two things to know about the labels:**

- **GEO's "tissue" field is swapped.** GEO lists the AT samples as "cancer" and the GBC
  samples as "adjacent". We followed the **sample names** (GBC = tumor, AT = adjacent)
  because they match the paper (7 tumor, 5 adjacent), and our results agree: the
  tumor-marker genes from the paper are higher in the GBC samples.
- **Patient pairing is our assumption.** GEO doesn't list patients, so we paired
  samples by number (GBC-1 with AT-1, etc.). GBC-2 was not used because there is no AT-2.

---

## 3. Workflow

```
 SRA (raw reads)
      │  download FASTQ files
      ▼
 nf-core/rnaseq on SDSC Expanse
   FastQC → Trim Galore → STAR → Salmon → MultiQC
      │
      ├──▶ MultiQC report (quality control)
      └──▶ gene count table (63,140 genes × 6 samples)
                 │  copy to laptop (via GitHub)
                 ▼
 Python analysis (run_analysis.py)
   filter → DESeq2 → PCA, volcano, heatmap → GSEA, ORA
                 │
                 ▼
 compare with the paper
```

---

## 4. Part 1: Processing the reads on SDSC Expanse

### What is Expanse and why we used it

[SDSC Expanse](https://www.sdsc.edu/systems/expanse/) is a supercomputer at the San Diego
Supercomputer Center. Aligning 6 RNA-seq samples to the human genome needs much more
memory and time than a laptop has (the run took about 14 hours), so we ran it there.
Expanse uses **Slurm** to schedule jobs: you submit a job with `sbatch`, and it runs when
computers are free.

### What nf-core/rnaseq does

[nf-core/rnaseq](https://nf-co.re/rnaseq) (version 3.22.1) is a ready-made, tested
pipeline for bulk RNA-seq. It runs every tool inside a **Singularity container**, so the
exact same software versions are used every time. Main steps:

| Step | Tool | What it does |
|---|---|---|
| Quality check | FastQC | Checks read quality for each FASTQ file |
| Trimming | Trim Galore | Removes adapters and low-quality bases |
| Alignment | STAR | Lines up reads against the human genome |
| Counting | Salmon | Counts how many reads come from each gene |
| Summary | MultiQC | Combines all the quality checks into one report |

Reference genome: **GRCh38, GENCODE release 46** (downloaded and checked with MD5 checksums).

nf-core/rnaseq does **not** compare groups. That is what Part 2 (Python) is for.

### Quality control: MultiQC

The MultiQC report is in [`reports/multiqc_report.html`](reports/multiqc_report.html)
(download it and open it in a browser). It shows, for every sample, how many reads
there were, how good their quality was, and how many lined up to the genome.

| Sample | Condition | Read pairs (millions) | % aligned to genome | % uniquely aligned | Duplication |
|---|---|---|---|---|---|
| GBC-1 (SRR30633527) | tumor | 37.0 | 98.0% | 92.7% | 38.0% |
| AT-1 (SRR30633532) | adjacent | 34.2 | 97.6% | 93.9% | 54.5% |
| GBC-3 (SRR30633525) | tumor | 23.3 | 97.8% | 94.6% | 30.2% |
| AT-3 (SRR30633531) | adjacent | 29.7 | 98.0% | 94.9% | 27.1% |
| GBC-4 (SRR30633524) | tumor | 30.7 | 98.1% | 95.0% | 28.4% |
| AT-4 (SRR30633530) | adjacent | 30.3 | 96.3% | 91.8% | 30.2% |

**All 6 samples passed quality control:**

- **Enough reads:** 23–37 million read pairs per sample (20 million or more is plenty for
  finding differentially expressed genes).
- **Very high alignment:** 96–98% of reads lined up to the genome, and 92–95% to just one
  place.
- **Clean libraries:** almost no ribosomal RNA (under 0.01%), GC content of 46–48% (normal
  for human), and only about 2% of bases removed by trimming.
- **Duplication** is 27–38% for most samples, which is normal for RNA-seq (very active
  genes produce many identical reads). AT-1 is higher (54%), but its other numbers are
  good, so we kept it. Differences in read depth between samples are corrected by DESeq2's
  normalization.

### How to run it (on Expanse or another Slurm cluster)

**No hard coding here either:** the scripts don't contain an account name, a user
name, folder paths or software versions. All the cluster settings are in **one file**,
[`conf/cluster.env`](conf/cluster.env), and the data settings are in a params file
and a list of run IDs. To run this on your own account or your own data, you only
edit those files, never the scripts.

**Step 0: get the code onto the cluster**

```bash
git clone git@github.com:nidahs/gbc-rnaseq.git
cd gbc-rnaseq
```

Run every command below from this folder.

**Step 1: set your cluster settings (one time)**

Open `conf/cluster.env` and change the values for your account:

| Setting | What it is | Our value |
|---|---|---|
| `SBATCH_ACCOUNT` | Your Slurm allocation | `gtw111` |
| `SBATCH_PARTITION` | Which queue to use | `shared` |
| `SBATCH_CONSTRAINT` | Node type (Expanse needs `lustre`; delete the line on other clusters) | `lustre` |
| `WORK_ROOT` | A big storage folder for FASTQs and pipeline files | `/expanse/lustre/projects/$SBATCH_ACCOUNT/$USER` |
| `CLUSTER_MODULES`, `SRA_MODULES` | Software modules to load | Expanse's Singularity, Anaconda and SRA Toolkit modules |
| `NEXTFLOW_CONDA_ENV` | The conda environment with Java and Nextflow | `$WORK_ROOT/envs/nextflow_env` |
| `RNASEQ_VERSION` | nf-core/rnaseq version | `3.22.1` |

Then load the settings. **Do this every time you log in**, before any `sbatch`:

```bash
source conf/cluster.env
mkdir -p logs
```

If you forget, the scripts stop right away with a message telling you to run it.

**Step 2: look up the samples (optional)**

```bash
bash scripts/fetch_metadata.sh GSE276931 PRJNA1159763 metadata
```

Downloads the GEO and SRA records and prints which SRA run is which sample, so you
can choose your samples. Put the run IDs you want, one per line, in a text file.
Ours is [`metadata/run_list.txt`](metadata/run_list.txt).

**Step 3: download the FASTQ files**

```bash
sbatch scripts/download_fastq.sh metadata/run_list.txt $WORK_ROOT/fastq
```

Downloads both FASTQ files for each run and compresses them. If the job stops
partway, just submit it again: finished runs are skipped.

**Step 4: make the samplesheet**

```bash
bash scripts/make_samplesheet.sh metadata/run_list.txt $WORK_ROOT/fastq samplesheet.csv
```

Writes `samplesheet.csv`, the list of samples and FASTQ files that nf-core/rnaseq reads.

**Step 5: get a reference genome**

Download a genome FASTA and a matching annotation GTF into `$WORK_ROOT`. We used
GENCODE release 46 (`GRCh38.primary_assembly.genome.fa.gz` and
`gencode.v46.primary_assembly.annotation.gtf.gz`) and checked them with GENCODE's MD5
checksums.

**Step 6: write your params file**

```bash
cp params/template.yaml params/my_study.yaml
```

Fill in the `<...>` values: the samplesheet, the output folder and the genome
files. Ours is [`params/gbc.yaml`](params/gbc.yaml).

**Step 7: test, then run**

```bash
sbatch scripts/run_rnaseq.sh params/test.yaml test,singularity   # small built-in test (~30 min)
sbatch scripts/run_rnaseq.sh params/my_study.yaml singularity     # your data
squeue -u $USER                                                   # check on your jobs
```

The run job starts Nextflow, which then submits every pipeline step as its own Slurm
job. If the run stops, submit the same command again: it continues from the last
finished step (`-resume`).

| File | What it's for | Edit it? |
|---|---|---|
| `conf/cluster.env` | Your account, partition, folders, modules, pipeline version | **Yes** |
| `params/template.yaml` | Blank pipeline settings to copy | Copy it |
| `params/gbc.yaml` | Our pipeline settings | Only for this dataset |
| `params/test.yaml` | Settings for the built-in test | No |
| `metadata/run_list.txt` | The SRA run IDs to download | **Yes**, for your samples |
| `conf/expanse.config` | Tells Nextflow how to submit each step to Slurm (reads `cluster.env`) | No |
| `scripts/fetch_metadata.sh` | Downloads GEO/SRA sample records | No |
| `scripts/download_fastq.sh` | Downloads and compresses FASTQ files | No |
| `scripts/make_samplesheet.sh` | Builds `samplesheet.csv` | No |
| `scripts/run_rnaseq.sh` | Starts nf-core/rnaseq | No |

**Output we kept:** `data/salmon.merged.gene_counts_length_scaled.tsv` (the gene count
table) and the MultiQC report. Everything after this runs on a laptop.

---

## 5. Part 2: Analyzing the gene counts in Python

### Setup (one time)

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

We used Python 3.14.5, PyDESeq2 0.6.0 and gseapy 1.3.2 (exact versions of everything
are in `requirements-lock.txt`).

### Run it

From the main project folder:

```bash
python run_analysis.py
```

That's it. This runs every step and saves:

- figures → `analysis_results/figures/`
- tables (CSV) → `analysis_results/tables/`

GSEA downloads gene sets from the internet, so you need to be online.

### What happens in each step

1. **Load and filter.** Reads the count table and the sample table, and checks that the
   sample names match. Removes genes with almost no reads (fewer than 10 reads in at
   least 3 samples): 19,040 of 63,140 genes are kept. This filter doesn't look at which
   group a sample is in, so it can't bias the results.
2. **Differential expression (DESeq2).** For every gene, tests whether it's different
   between tumor and adjacent. The design is `~ patient + condition`, which means "compare
   tumor vs. adjacent **within each patient**," so differences between people don't
   get counted as tumor effects. A gene counts as a **DEG** if adjusted p-value (padj) < 0.05
   and |log2 fold change| > 1 (at least 2 times higher or lower).
3. **Plots.** PCA, volcano plot and heatmap (see Results).
4. **Pathway analysis.** GSEA and ORA (see Results).

---

## 6. No hard coding: using this code with your own data

Every setting is in **one file**, [`analysis/config.yaml`](analysis/config.yaml). None of
the Python files contain file names, sample names, group names, cutoffs or colors.
To use your own data, **you only edit a copy of `config.yaml`**, never the Python code.

**Steps:**

1. Make a copy of the config: `cp analysis/config.yaml my_config.yaml`
2. Open `my_config.yaml` and change the settings below.
3. Run: `python run_analysis.py --config my_config.yaml`

| Setting | What to put | Our value |
|---|---|---|
| `counts` | Path to your gene count table (genes as rows, samples as columns) | `data/salmon.merged.gene_counts_length_scaled.tsv` |
| `metadata` | Path to your sample table (CSV, one row per sample) | `metadata/samples.csv` |
| `sample_column` | Column with sample IDs (must match the count table's column names) | `sample` |
| `condition_column` | Column with the group of each sample | `condition` |
| `pair_column` | Column that links the paired samples (`null` if unpaired) | `patient` |
| `label_column` | Column with short names for the plots | `geo_title` |
| `design` | DESeq2 formula: `"~ pair + condition"` if paired, `"~ condition"` if unpaired | `"~ patient + condition"` |
| `reference` | The "baseline" group | `adjacent` |
| `treatment` | The group compared against the baseline | `tumor` |
| `group_colors` | A color for each group | plum and teal |
| `organism` | For pathway analysis | `human` |
| `label_genes` | Genes you want highlighted on the volcano plot | the paper's 7 genes |

The cutoffs (padj, log2FC, filtering) and the GSEA settings are in the same file and
can be changed the same way.

If something is wrong (a typo in a setting name, a file that doesn't exist, a column
that isn't in your table), the program stops and tells you what to fix.

### Paired and unpaired designs

**We used and tested a paired design:** each patient has one tumor sample and one
adjacent sample, and the design formula includes the patient column
(`~ patient + condition`). Pairing compares tumor with adjacent tissue from the
same person, so differences between people don't get counted as tumor effects.

**The code can also run an unpaired design** (two groups of different subjects). In
the config, set:

```yaml
pair_column: null
design: "~ condition"
```

We checked that this works on simulated practice data, but all the results in this
README come from the paired analysis.

### What each file does

| File | What it does |
|---|---|
| `analysis/config.yaml` | **All the settings** (the only file you edit) |
| `run_analysis.py` | The command you run. Reads the config and starts everything |
| `gbc_analysis/pipeline.py` | Runs the steps in order and saves all figures and tables |
| `gbc_analysis/config.py` | Reads `config.yaml` and checks it for mistakes |
| `gbc_analysis/data.py` | Loads the counts and sample table, filters low-count genes |
| `gbc_analysis/de.py` | Runs DESeq2 |
| `gbc_analysis/plots.py` | Makes the PCA, volcano, heatmap and GSEA plots |
| `gbc_analysis/enrichment.py` | Runs GSEA and ORA |

---

## 7. Results

### PCA: on all genes

![PCA](analysis_results/figures/pca.png)

**What it is:** PCA squeezes thousands of genes into 2 numbers per sample, so we can see
which samples look alike. Each dot is a sample; the lines connect the two samples
from the same patient.

**Which genes:** the PCA uses **all 19,040 genes** that passed the low-count filter (the
setting `pca_top_genes: null`). We did **not** use only the differentially expressed genes.
Picking genes that are already known to differ between groups would make the groups
separate on purpose, so the plot would prove nothing.

**What we see:**
- **PC1 (48.0% of the variation) separates every tumor from every adjacent sample.** The
  biggest difference in the data is tumor vs. adjacent.
- Adjacent samples cluster tightly; tumors are more spread out, since tumors differ more
  between patients.
- **PC2 (22.3%) mostly separates patient P1 from the others.** Differences between people
  are real, which is why we included `patient` in the DESeq2 design.

### Differentially expressed genes (DEGs)

**1,450 DEGs: 806 higher in tumor and 644 lower in tumor** (padj < 0.05, |log2FC| > 1).
The full list is in `analysis_results/tables/de_results_significant.csv`.

- **Most significant genes higher in tumor:** PIGR, ELF3, SLC44A4, MUC13, EHF, ONECUT2,
  FAM83E, KRT19, TMC5, AGR2. These are mostly **epithelial** genes. Gallbladder cancer is an
  adenocarcinoma (a cancer of epithelial cells), so tumor samples contain many more
  epithelial cells.
- **Most significant genes lower in tumor:** IL6, PTX3, CCN5, CD300E, CMKLR2, MEDAG, GDF6,
  BMP3, NR4A3, PTGER3. These are mostly **stromal and inflammatory** genes, from the
  connective tissue and immune cells that make up more of the adjacent tissue.

### Heatmap of the top 50 DEGs

![Heatmap](analysis_results/figures/heatmap_top_degs.png)

The 50 genes with the smallest padj. Red = higher than that gene's average, blue = lower.
The samples split into tumor and adjacent on their own (the tree at the top). All 50 genes
are higher in tumor, and most are epithelial genes (EPCAM, KRT19, CLDN4, ELF3, AGR2, MUC13).

### Volcano plot

![Volcano plot](analysis_results/figures/volcano.png)

Each dot is a gene. Right = higher in tumor, left = lower in tumor, higher up = more
significant. Colored dots are DEGs. The 10 most significant genes in each direction are
labeled, and the paper's 7 genes are labeled in bold.

**The paper's genes of interest are mostly not significant here:**

| Gene | log2FC | padj | Significant here? |
|---|---|---|---|
| NEK2 | 3.35 | 0.032 | Yes |
| CDCA3 | 1.88 | 0.14 | No |
| KIF14 | 1.83 | 0.29 | No |
| CENPF | 1.55 | 0.24 | No |
| KIF18A | 1.41 | 0.54 | No |
| NUF2 | 1.12 | 0.62 | No |
| CDK1 | 0.93 | 0.50 | No |

**Why did the authors focus on these genes?** They are cell-division (proliferation)
genes, which tumors often turn up. The authors found them in their RNA-seq results and
then checked them with **qRT-PCR**, a separate lab test that measures one gene at a time.
qRT-PCR confirmed that all 7 are higher in GBC tissue.

**Why aren't they significant in our analysis?**

- **They do go in the same direction.** All 7 have a positive log2FC (higher in tumor),
  and 6 of 7 are at least 2 times higher. So our data agree with the paper; the
  difference just isn't strong enough to pass our cutoff.
- **We used fewer samples.** We had 3 pairs; the paper used 12 samples, and the qRT-PCR
  used more tissue samples. With few samples, moderate changes that vary between
  patients are hard to prove statistically.
- **We used a stricter cutoff.** We used the *adjusted* p-value (padj < 0.05), which
  corrects for testing ~19,000 genes at once. The paper used the *unadjusted* p-value
  (P < 0.05), which lets more genes through.
- **The tumors differ from each other.** The PCA shows the tumors are spread out, so a
  gene can be high in one tumor and only slightly up in another.
- **qRT-PCR is a different method.** It measures one gene very precisely, while RNA-seq
  measures all genes at once with more noise per gene.

So "not significant" here means "**not enough evidence with 3 pairs**," not "not
increased." GSEA (next) supports this: cell-division pathways are higher in tumor as
a group.

### GSEA (Gene Set Enrichment Analysis)

![GSEA Hallmark](analysis_results/figures/gsea_MSigDB_Hallmark_2020.png)

**What it is:** instead of looking at one gene at a time, GSEA ranks **all** genes from
"most up in tumor" to "most down in tumor" and asks whether the genes of a known pathway
are bunched at the top or the bottom. It has no cutoff, so it can detect pathways where
many genes go up a little. **Positive NES = higher in tumor**, negative = higher in
adjacent tissue. Faded bars are not significant (FDR q ≥ 0.25).

Gene sets: MSigDB Hallmark 2020 (shown) and KEGG 2021 (`gsea_KEGG_2021_Human.png`).

**Higher in tumor:**
- **G2-M checkpoint and E2F targets:** cell division. This is the same biology as the
  paper's 7 genes (NEK2, CDK1, CENPF, ...), so GSEA confirms the paper's main finding
  even though most of those genes aren't significant on their own.
- **Estrogen response (early and late):** many of these genes are epithelial genes.
- **Glycolysis:** tumors often switch to using more glucose for energy.

**Higher in adjacent tissue:**
- **Epithelial–mesenchymal transition (EMT):** connective tissue (stroma) genes.
- **TNF-α/NF-κB, inflammatory response, IL-6/JAK/STAT3, interferon-γ:** immune and
  inflammation genes.
- **Hypoxia, adipogenesis, myogenesis:** fat and muscle tissue genes, which make up more
  of the normal gallbladder wall.

Full results: `analysis_results/tables/gsea_MSigDB_Hallmark_2020.csv`. We also ran ORA
(a test of only the significant genes against GO and KEGG, like the paper did);
results are in `analysis_results/tables/ora_*.csv`.

---

## 8. Comparison with the original study

| | Gao et al. 2025 | This project |
|---|---|---|
| Samples | 7 tumor + 5 adjacent (unpaired) | 3 tumor + 3 adjacent (paired) |
| Read processing | HISAT2 + HTSeq | nf-core/rnaseq: STAR + Salmon |
| Genome | hg38 | GRCh38, GENCODE v46 |
| DE tool | DESeq2 (R) | PyDESeq2 (Python) |
| DEG cutoff | P < 0.05 (unadjusted), \|log2FC\| > 1 | padj < 0.05, \|log2FC\| > 1 |
| DEGs found | 1,938 (876 up, 1,062 down) | 1,450 (806 up, 644 down) |
| Pathways | GO and KEGG | GSEA (Hallmark, KEGG) + GO/KEGG ORA |
| Main finding | Cell-division genes up in GBC | Cell-division pathways up in GBC (GSEA); all 7 genes up, NEK2 significant |

**Overall:** we found a similar number of DEGs and the same main biology (cell division
up in tumor), even with fewer samples, a different pipeline and a stricter cutoff.

---

## 9. Limitations

- **Only 3 pairs.** This limits our power to detect moderate changes.
- **Little room for estimating variability.** The paired design uses up some of the
  information in 6 samples; PyDESeq2 gives a warning about this.
- **Assumed labels.** Tumor/adjacent comes from the sample names, and the pairing from
  the sample numbers.
- **Different methods from the paper.** Different aligner, genome version and cutoff,
  so the DEG numbers can't be compared one-to-one.

---

## 10. Folder structure

```
gbc-rnaseq/
├── README.md                      # this file
├── run_analysis.py                # run the Python analysis
├── analysis/config.yaml           # ALL settings for the Python analysis
├── gbc_analysis/                  # Python code (config, data, de, plots, enrichment, pipeline)
├── analysis_results/
│   ├── figures/                   # PCA, volcano, heatmap, GSEA plots
│   └── tables/                    # DEGs, counts, PCA, GSEA, ORA tables
├── data/                          # gene count table from nf-core/rnaseq
├── metadata/                      # sample table, run list, original GEO/SRA records
├── reports/multiqc_report.html    # quality control report
├── conf/cluster.env               # ALL cluster settings (account, folders, modules)
├── conf/expanse.config            # Nextflow settings for Slurm on Expanse
├── scripts/                       # download, samplesheet and pipeline scripts
├── params/                        # nf-core/rnaseq settings (template, test, real run)
├── samplesheet.csv                # FASTQ files for nf-core/rnaseq
├── requirements.txt               # Python packages
└── requirements-lock.txt          # exact package versions
```

## 11. Acknowledgements

Data from Gao et al. (2025), GEO GSE276931. Computing on SDSC Expanse (allocation
gtw111). Made with help from Claude (Anthropic); the chat is included with the project
submission.
