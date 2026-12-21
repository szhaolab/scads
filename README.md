# scads (Single Cell ATAC-seq Disease Score)  <img src="man/figures/scads_logo_gemini.png" align="right" height="139" style="float:right; height:139px;" />

The goal of `scads` is to provide a statistical framework for integrating GWAS and scATAC-seq data for quantifying genetic disease risk in single cells.

## Prerequisites

- **R** (>= 4.0)
- **Python 3** (>= 3.8)
- **Conda** (Miniconda or Anaconda) — needed to manage Python dependencies
- **Git**

## System requirements

- **Operating systems:** tested on Linux (Rocky Linux 8, x86_64) with R 4.3.3 and on macOS 14 (Apple Silicon) with R 4.3.2; Python 3.11 in the `polyfun` conda environment (Step 3).
- **Dependencies:** the R packages listed in `DESCRIPTION` (CRAN and Bioconductor; Step 4) and the Python packages of polyFUN and LDSC (Step 3).
- **Hardware:** no non-standard hardware. The demo runs on a desktop computer (under 1 GB of memory). Full datasets need more: in the SCADS paper, topic modelling of 33,819 cells × 452,004 peaks used up to about 195 GB of memory on a compute node with 16 CPUs, and a 10,484-cell dataset about 16 GB.

## Installation

> **Typical install time:** ~40 minutes on a normal desktop computer if starting with fresh R (tested on macOS Apple Silicon with a ~20 MB/s connection). The dominant cost is Step 4 (Bioconductor dependencies) for first-time installs on a fresh R  (~33 min) . Reference data download time (Step 6) will vary with internet speed.

### Step 1: Install Miniconda (if not already installed)

Skip this step if you already have conda available.

**macOS (Apple Silicon):**
```bash
curl -fsSL https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-arm64.sh -o /tmp/miniconda.sh
bash /tmp/miniconda.sh -b -p ~/miniconda3
~/miniconda3/bin/conda init zsh   # or bash, depending on your shell
```

**macOS (Intel):**
```bash
curl -fsSL https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-x86_64.sh -o /tmp/miniconda.sh
bash /tmp/miniconda.sh -b -p ~/miniconda3
~/miniconda3/bin/conda init zsh
```

**Linux:**
```bash
curl -fsSL https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -o /tmp/miniconda.sh
bash /tmp/miniconda.sh -b -p ~/miniconda3
~/miniconda3/bin/conda init bash
```

Restart your shell after running `conda init`.

### Step 2: Install polyFUN and LDSC

Clone both repositories:

```bash
git clone https://github.com/omerwe/polyfun.git ~/polyfun
git clone https://github.com/bulik/ldsc.git ~/ldsc
```

### Step 3: Create the Python environment

Create a conda environment with the required Python dependencies:

```bash
conda create -n polyfun python=3.11 -y
conda activate polyfun
pip install numpy scipy pandas scikit-learn pyarrow tqdm bitarray networkx pandas-plink packaging pybedtools
```

Verify the installation:

```bash
python ~/polyfun/ldsc.py -h
python ~/ldsc/make_annot.py -h
```

Both commands should print usage information without errors.

### Step 4: Install Bioconductor dependencies

`scads` depends on several Bioconductor packages that are not available on CRAN. Install them first from within R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "SummarizedExperiment",
  "rtracklayer",
  "plyranges",
  "IRanges",
  "GenomicRanges",
  "BSgenome",
  "Biostrings"
))
```

> **Note:** If `plyranges` fails to install due to a `vctrs` version conflict, install `vctrs` from source first:
> ```r
> install.packages("vctrs", type = "source")
> ```
> Then retry `BiocManager::install("plyranges")`.

### Step 5: Install scads

**Option A:** Install directly from GitHub (recommended):

```r
install.packages("remotes")
remotes::install_github("szhaolab/scads")
```

**Option B:** Install from a local clone:

```bash
git clone https://github.com/szhaolab/scads.git
```

```r
remotes::install_local("path/to/scads")
```

### Step 6: Download S-LDSC reference data

`scads` requires reference files from the S-LDSC baseline LD v2.2 model (hg19), which can be found [here](https://zenodo.org/records/10515792). Download and extract them into a local directory (e.g., `~/LDSCORE/`). Note: If you want to use hg38 build, please download the corresponding files in `GRCh38.tgz`. 

> **Disk usage:** The compressed downloads total ~1 GB. After extraction, the reference data requires ~4 GB.

```bash
mkdir -p ~/LDSCORE && cd ~/LDSCORE

# Download from Zenodo (~1 GB total)
curl -fSL -o 1000G_Phase3_plinkfiles.tgz \
  "https://zenodo.org/records/10515792/files/1000G_Phase3_plinkfiles.tgz?download=1"
curl -fSL -o 1000G_Phase3_baselineLD_v2.2_ldscores.tgz \
  "https://zenodo.org/records/10515792/files/1000G_Phase3_baselineLD_v2.2_ldscores.tgz?download=1"
curl -fSL -o 1000G_Phase3_frq.tgz \
  "https://zenodo.org/records/10515792/files/1000G_Phase3_frq.tgz?download=1"
curl -fSL -o 1000G_Phase3_weights_hm3_no_MHC.tgz \
  "https://zenodo.org/records/10515792/files/1000G_Phase3_weights_hm3_no_MHC.tgz?download=1"
curl -fSL -o hm3_no_MHC.list.txt \
  "https://zenodo.org/records/10515792/files/hm3_no_MHC.list.txt?download=1"

# Extract
tar -xzf 1000G_Phase3_plinkfiles.tgz
tar -xzf 1000G_Phase3_frq.tgz
tar -xzf 1000G_Phase3_weights_hm3_no_MHC.tgz

# Baseline LD extracts flat files, so create a subdirectory first
mkdir -p 1000G_Phase3_baselineLD_v2.2_ldscores
tar -xzf 1000G_Phase3_baselineLD_v2.2_ldscores.tgz -C 1000G_Phase3_baselineLD_v2.2_ldscores
```

### Step 7: Verify the installation

```r
library(scads)
data("demo_count_matrix")
dim(demo_count_matrix)
```

### Running scads

When running `scads`, you must activate the `polyfun` conda environment **before** starting R, so that `python3` resolves to the environment with the required dependencies:

```bash
conda activate polyfun
R
```

In your R session, point `scads` to the polyFUN and LDSC directories:

```r
scads_res <- scads(
  ...,
  polyfun_code_dir = "~/polyfun/",
  ldsc_code_dir    = "~/ldsc/",
  ...
)
```

### Demo

- **Data:** the package ships a small simulated dataset, `data("demo_count_matrix")`, and GWAS summary statistics for chromosome 10, `system.file("extdata", "SIM_sumstats_chr10.txt.gz", package = "scads")`.
- **Instructions:** follow the [quick start](https://szhaolab.github.io/scads/articles/QuickStart.html).
- **Expected output:** a score, one-sided p-value and FDR for every cell, plus the topic enrichments; a saved copy of the result is `system.file("extdata", "demo_results.rds", package = "scads")`.
- **Expected run time on a desktop computer:** about 1 minute for topic modelling and about 8 minutes per topic for S-LDSC on the chromosome 10 demo (see the run-time table in the quick start).

To reproduce the main figures of the SCADS paper, see [scads_paper](https://github.com/szhaolab/scads_paper).

See the [quick start](https://szhaolab.github.io/scads/articles/QuickStart.html) and the [step-by-step tutorial](https://szhaolab.github.io/scads/articles/StepByStep.html) for complete examples. In sparse settings, when high-quality fine-mapping results are available (for example with in-sample LD), SCADS can also estimate the topic enrichments from fine-mapping: [Fine-mapped topic enrichment](https://szhaolab.github.io/scads/articles/FineMappedAlternative.html) describes this version, when to use it (when the S-LDSC rank FDR is high) and the selection rule used in the SCADS paper (`select_enrichment()`).

# Reference

 scads: See [preprint](https://www.biorxiv.org/content/10.64898/2026.04.27.721080v1)

 > Liyang Yu, Luke T Deary, Qiaoxue Liu, Qirui Zhang, Siming Zhao. Connecting polygenic disease risk to cell states and regulatory programs through single-cell chromatin accessibility. *bioRxiv* 2026.04.27.721080; doi: https://doi.org/10.64898/2026.04.27.721080

 LDSC/polyFUN: See [software](https://github.com/omerwe/polyfun) and [paper](https://www.nature.com/articles/s41588-020-00735-5)
 
 fastTopics: See [method](https://github.com/stephenslab/fastTopics) and [paper](https://doi.org/10.1186/s13059-023-03067-9)
 
 
