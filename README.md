# Phylogeny Insights on Plants Chloroplasts

<!-- STANDARDS_BADGES_START -->
[![CI](https://github.com/Runtime-Slayers/Phylogeny_Insights_On_Plants_Chloroplasts/actions/workflows/ci.yml/badge.svg)](https://github.com/Runtime-Slayers/Phylogeny_Insights_On_Plants_Chloroplasts/actions/workflows/ci.yml)
[![CodeQL](https://github.com/Runtime-Slayers/Phylogeny_Insights_On_Plants_Chloroplasts/actions/workflows/codeql.yml/badge.svg)](https://github.com/Runtime-Slayers/Phylogeny_Insights_On_Plants_Chloroplasts/actions/workflows/codeql.yml)
[![OpenSSF Scorecard](https://api.scorecard.dev/projects/github.com/Runtime-Slayers/Phylogeny_Insights_On_Plants_Chloroplasts/badge)](https://scorecard.dev/viewer/?uri=github.com/Runtime-Slayers/Phylogeny_Insights_On_Plants_Chloroplasts)
[![fair-software.eu (3/5)](https://img.shields.io/badge/fair--software.eu-%E2%97%8F%20%20%E2%97%8F%20%20%E2%97%8B%20%20%E2%97%8F%20%20%E2%97%8B-yellow)](https://fair-software.eu)
[![REUSE status](https://api.reuse.software/badge/github.com/Runtime-Slayers/Phylogeny_Insights_On_Plants_Chloroplasts)](https://api.reuse.software/info/github.com/Runtime-Slayers/Phylogeny_Insights_On_Plants_Chloroplasts)
[![codecov](https://codecov.io/gh/Runtime-Slayers/Phylogeny_Insights_On_Plants_Chloroplasts/graph/badge.svg)](https://codecov.io/gh/Runtime-Slayers/Phylogeny_Insights_On_Plants_Chloroplasts)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)
<!-- ZENODO_DOI_BADGE -->
<!-- SWHID_BADGE -->
<!-- RRID_BADGE -->
<!-- BIOTOOLS_BADGE -->
<!-- OSF_BADGE -->
<!-- OPENSSF_BEST_PRACTICES_BADGE -->
<!-- READTHEDOCS_BADGE -->
<!-- PREPRINT_OR_JOSS_BADGE -->
<!-- STANDARDS_BADGES_END -->

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.11+](https://img.shields.io/badge/python-3.11+-blue.svg)](https://www.python.org/downloads/)
[![Bioinformatics](https://img.shields.io/badge/bioinformatics-phylogeny-green.svg)]()
[![RAxML-NG](https://img.shields.io/badge/phylogenetics-RAxML--NG-orange.svg)]()

A professional bioinformatics and machine learning pipeline for reconstructing and analyzing plant chloroplast genome phylogeny. This repository integrates Maximum Likelihood (ML) molecular phylogenetics using **RAxML-NG** with alignment-free **Chaos Game Representation (CGR)** sequence analysis and machine learning clustering models.

---

## 🧬 Project Overview & Workflow

Chloroplast genomes (plastomes) provide critical evolutionary markers due to their conserved structure and uniparental inheritance in most plants. This project comparative-analyzes plant relationships by aligning conserved chloroplast marker sequences and generating alignment-free digital signatures (CGR) to uncover species-to-family groupings.

```mermaid
graph TD
    A[Chloroplast FASTA Genomes] --> B[Sequence Preprocessing & Alignments]
    A --> C[Alignment-Free CGR Mapping]
    
    B --> D[PHYLIP MSA Files]
    C --> E[2D CGR Frequency Matrices]
    
    D --> F[RAxML-NG ML Tree Search]
    E --> G[Cosine Similarity Heatmaps]
    E --> H[ML Clustering & Classification]
    
    F --> I[Trees: GTR+G, GTR+G+I, SYM+G]
    H --> J[KMeans, Hierarchical & RF Metrics]
    H --> K[Phylogenetic Network Map]
    
    style A fill:#f9f,stroke:#333,stroke-width:2px
    style I fill:#bbf,stroke:#333,stroke-width:2px
    style G fill:#dfd,stroke:#333,stroke-width:2px
    style J fill:#dfd,stroke:#333,stroke-width:2px
```

---

## 📂 Repository Directory Layout

```
├── .gitignore                   # Ignores OS metadata, local caches, and manuscript PDF/word files
├── LICENSE                      # MIT License
├── README.md                    # Core project documentation
├── requirements.txt             # Pinpoint python library dependencies
├── data/
│   ├── fasta_sequences/         # Sub-dataset of 25 chloroplast FASTA sequences
│   ├── final_review_fasta/      # Full review dataset of 100 chloroplast FASTA sequences
│   └── alignments/              # Multiple Sequence Alignments (MSA) in PHYLIP format (.phy)
├── src/
│   ├── cgr_analysis.py          # Script generating 2D CGRs, similarity matrices, and heatmaps
│   └── ml_classification.py     # Supervised Random Forest & Unsupervised KMeans/Agglomerative models
├── scripts/
│   └── run_raxml.sh             # Shell script executing tree searches under three evolutionary models
├── results/
│   ├── trees/                   # Generated phylogenetic tree plots (.png, .jpeg)
│   ├── cgr_outputs/             # CGR density images and cosine similarity heatmaps
│   ├── ml_outputs/              # Classification metrics and spring-layout network diagrams
│   └── raxml_outputs/           # Raw logs, best trees, and checkpoints from RAxML-NG runs
└── docs/
    ├── ethics/                  # Plant patent case studies and ethical parameters
    ├── species_usage/           # Documentation listing selected plant species and families
    └── notebooks_and_logs/      # PDF exports of terminal run logs and Colab files
```

---

## 🛠️ Installation & Setup

### 1. RAxML-NG Installation
To execute the tree searches, download the Maximum Likelihood tool **RAxML-NG**:
* **macOS (Apple Silicon M-series/Intel)** via Homebrew:
  ```bash
  brew install raxml-ng
  ```
* **Linux / WSL** via Conda:
  ```bash
  conda install -c bioconda raxml-ng
  ```

### 2. Python Packages Installation
Set up a clean virtual environment and install the pinned dependencies:
```bash
conda create -n chloroplast_env python=3.11 -y
conda activate chloroplast_env
pip install -r requirements.txt
```

---

## 💻 Script Usage

### 1. Chaos Game Representation & Cosine Similarity
Processes chloroplast sequences, transforms them into 2D fractal density grids, and calculates pairwise cosine similarity metrics.
```bash
python3 src/cgr_analysis.py \
    --data-dir data/fasta_sequences \
    --out-dir results/cgr_outputs \
    --grid-size 1000
```
* **Key Output:** `results/cgr_outputs/cgr_similarity_heatmap.png` — similarity heatmap for digital sequence profiles.
* **Metadata Output:** `results/cgr_outputs/similarity_matrix.csv` — raw similarity coordinates.

### 2. Machine Learning Classification & Clustering
Converts sequences to one-hot numeric markers, runs supervised Random Forest classification alongside unsupervised KMeans and Hierarchical/Agglomerative Clustering.
```bash
python3 src/ml_classification.py \
    --data-dir data/fasta_sequences \
    --out-dir results/ml_outputs \
    --n-clusters 5
```
* **Key Output:** `results/ml_outputs/phylogeny_network_map.png` — network diagram colored by sequence cluster.
* **Terminal output** reports F1-score, Precision, and Recall validation benchmarks.

### 3. Tree Reconstruction Execution
Performs phylogenetic searches using Maximum Likelihood over multiple core threads:
```bash
bash scripts/run_raxml.sh
```

---

## 🔬 Evolutionary Substitution Models Used

| Evolutionary Model | Parameters Description | Focus Area |
| :--- | :--- | :--- |
| **GTR + G** | General Time Reversible substitution matrix + Gamma rate heterogeneity | Standard nucleotide variation across sites |
| **GTR + G + I** | GTR + Gamma + Proportion of invariant (evolutionary static) sites | Sequence sets containing highly conserved core regions |
| **SYM + G** | Symmetrical model (equal base frequencies) + Gamma rate heterogeneity | Balanced-frequency chloroplast barcode regions |

---

## 📄 Licensing & Open Source Contributions

This project is licensed under the **MIT License** — feel free to modify, extend, and collaborate on this codebase. 

*Note: Manuscript drafts, presentation slides (`.pptx`), and biological report PDFs (`Report_Final_biology.pdf`) are explicitly excluded from tracking in this repository per directory rules.*
