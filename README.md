# Phylogeny Insights on Plants Chloroplasts

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![Bioinformatics](https://img.shields.io/badge/bioinformatics-phylogeny-green.svg)]()

This repository contains the codebase, datasets, alignments, and results for a comparative phylogenetic study of plant chloroplast genomes. The project implements two primary methods for phylogenetic reconstruction and comparative analysis:
1. **Phylogenetic Tree Reconstruction:** Employs Maximum Likelihood (ML) tree searches using **RAxML-NG** under multiple evolutionary substitution models (`GTR+G`, `GTR+G+I`, and `SYM+G`).
2. **Alignment-Free Sequence Analysis:** Implements **Chaos Game Representation (CGR)** of DNA sequences combined with cosine similarity matrices, as well as machine learning algorithms (Supervised Random Forest, Unsupervised KMeans, and Agglomerative Clustering) to analyze chloroplast barcode relationships.

---

## Repository Structure

The files in this repository are structured as follows:

```
├── .gitignore                   # Ignore OS caches, temporary clone files, and manuscript drafts
├── LICENSE                      # MIT License
├── README.md                    # Comprehensive project documentation
├── requirements.txt             # Python libraries needed to run the scripts
├── data/
│   ├── fasta_sequences/         # Sub-dataset of 25 chloroplast FASTA sequences
│   ├── final_review_fasta/      # Full dataset of 100 chloroplast FASTA sequences
│   └── alignments/              # Multiple sequence alignments in PHYLIP format (.phy)
├── src/
│   ├── cgr_analysis.py          # Chaos Game Representation matrix & similarity heatmap generator
│   └── ml_classification.py     # Supervised Classification & Unsupervised Clustering script
├── scripts/
│   └── run_raxml.sh             # Shell script executing maximum likelihood searches using RAxML-NG
├── results/
│   ├── trees/                   # Reconstructed phylogenetic trees (GTR+G, GTR+G+I, SYM+G)
│   ├── cgr_outputs/             # Generated CGR density plots and cosine similarity matrix heatmap
│   ├── ml_outputs/              # Clustering network maps and metric logs
│   └── raxml_outputs/           # Raw outputs from RAxML-NG run iterations
└── docs/
    ├── ethics/                  # Case studies and patent reviews
    ├── species_usage/           # Documentation listing selected plant species and families
    └── notebooks_and_logs/      # PDF prints of original Colab notebooks and terminal outputs
```

---

## Prerequisites & Installation

### 1. External Tools (RAxML-NG)
To perform Maximum Likelihood tree searches, you must have `raxml-ng` installed.
- **On macOS (Apple Silicon M-series/Intel):**
  Using Homebrew is recommended:
  ```bash
  brew install raxml-ng
  ```
- **On Linux / WSL:**
  You can download the pre-compiled binary or install via Conda (Bioconda channel):
  ```bash
  conda install -c bioconda raxml-ng
  ```

### 2. Python Environment & Libraries
Set up a clean virtual environment and install the required dependencies:
```bash
# Create a conda or venv environment
conda create -n phylo_env python=3.11 -y
conda activate phylo_env

# Install python packages
pip install -r requirements.txt
```

---

## Usage Instructions

### 1. Chaos Game Representation (CGR) Analysis
This script processes DNA sequences in FASTA format, generates continuous coordinate mappings for nucleotides (`A`, `T`, `G`, `C`), creates 2D frequency images, computes pairwise cosine similarities, and saves the similarity heatmap.

```bash
python3 src/cgr_analysis.py --data-dir data/fasta_sequences --out-dir results/cgr_outputs --grid-size 1000
```
**Outputs Generated:**
- `results/cgr_outputs/cgr_<species>.png`: Continuous CGR matrix density plot for each species.
- `results/cgr_outputs/cgr_similarity_heatmap.png`: High-resolution cosine similarity heatmap.
- `results/cgr_outputs/similarity_matrix.csv`: Raw pairwise similarity CSV.

### 2. Machine Learning Clustering & Classification
This script pads DNA barcode sequences to a uniform length, performs supervised and unsupervised learning, and visualizes the relationships as a network map:

```bash
python3 src/ml_classification.py --data-dir data/fasta_sequences --out-dir results/ml_outputs --n-clusters 5
```
**Outputs Generated:**
- Evaluates classification scores (Precision, Recall, F1) for Random Forest, KMeans, and Agglomerative Clustering.
- `results/ml_outputs/phylogeny_network_map.png`: A network graph where nodes representing species are grouped and colored based on cluster alignment.

### 3. Maximum Likelihood Tree Generation (RAxML-NG)
You can run maximum likelihood phylogenetic tree reconstructions using the command templates compiled in the bash script:

```bash
bash scripts/run_raxml.sh
```
This script runs three different evolutionary models (`GTR+G`, `GTR+G+I`, `SYM+G`) on the primary alignment `data/alignments/FinalReview_Phylip.phy` and outputs files directly into `results/raxml_outputs/`.

---

## Methods Summary

### 1. Evolutionary Substitution Models
Substitution models describe the rate at which different nucleotides replace each other over evolutionary time:
* **GTR+G (General Time Reversible + Gamma):** Allows for variable rates of substitutions between all base pairs and models rate heterogeneity across sites using a Gamma distribution.
* **GTR+G+I (General Time Reversible + Gamma + Invariant Sites):** Adds a proportion of evolutionary static (invariant) sites to the GTR+G model.
* **SYM+G (Symmetrical model + Gamma):** Restricts base frequencies to be equal ($A=T=G=C=0.25$) but maintains symmetric substitution rates between bases.

### 2. Chaos Game Representation (CGR)
CGR is an alignment-free method that plots DNA sequences in a square space where the vertices correspond to the four nucleotides. Beginning at the center, each step moves halfway towards the vertex representing the next nucleotide in the sequence. The resulting density of points provides a unique visual signature of the sequence's composition.

---

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details. All code, datasets, and visualizations are freely available for academic use and open contributions.

---

## Notes on Exclusions
Per project configurations, all presentation slides, PPT files, and manuscript drafts (e.g., `Report_Final_biology.pdf`, `Final PPT & Report_Matter/`) have been excluded from this public repository using git tracking rules. They are kept locally in the workspace but ignored in upstream commits.
