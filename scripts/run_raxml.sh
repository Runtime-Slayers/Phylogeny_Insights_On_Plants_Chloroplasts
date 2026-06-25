#!/bin/bash
# Description: Example commands for executing RAxML-NG on PHYLIP multiple sequence alignments.
# Ensure that raxml-ng is installed (e.g. via homebrew: `brew install raxml-ng` or conda).

set -e

ALIGNMENT_PATH="data/alignments/FinalReview_Phylip.phy"
OUTPUT_DIR="results/raxml_outputs"

mkdir -p "$OUTPUT_DIR"

echo "=== Running RAxML-NG under GTR+G model (Saran's test run) ==="
raxml-ng --msa "$ALIGNMENT_PATH" \
         --model GTR+G \
         --prefix "$OUTPUT_DIR/saran_gtr_g_tree" \
         --seed 15 \
         --threads 2

echo "=== Running RAxML-NG under GTR+G+I model ==="
raxml-ng --msa "$ALIGNMENT_PATH" \
         --model GTR+G+I \
         --prefix "$OUTPUT_DIR/saran_gtr_g_i_tree" \
         --seed 32 \
         --threads 2

echo "=== Running RAxML-NG under SYM+G model (Likith's test run) ==="
raxml-ng --msa "$ALIGNMENT_PATH" \
         --model SYM+G \
         --prefix "$OUTPUT_DIR/likith_sym_g_tree" \
         --seed 125 \
         --threads 2
