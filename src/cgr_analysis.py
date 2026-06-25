#!/usr/bin/env python3
"""
Chaos Game Representation (CGR) and Sequence Similarity Analysis
This script generates Chaos Game Representation matrices for DNA sequences,
computes cosine similarity matrices between species, and plots similarity heatmaps.
"""

import os
import glob
import argparse
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial.distance import cosine

# Mapping nucleotides to fixed corner positions in CGR space
CORNER_MAPPING = {
    'A': (0, 0),
    'T': (0, 1),
    'G': (1, 1),
    'C': (1, 0)
}

def load_fasta_manual(folder_path):
    """
    Load all FASTA sequences from a given folder.
    
    Parameters:
        folder_path (str): Path to the directory containing .fasta files.
        
    Returns:
        dict: A dictionary mapping sequence/file identifiers to DNA sequence strings.
    """
    sequences = {}
    
    # Search for all fasta and fa files in the directory
    fasta_files = glob.glob(os.path.join(folder_path, "*.fasta")) + glob.glob(os.path.join(folder_path, "*.fa"))
    
    if not fasta_files:
        print(f"Warning: No FASTA files found in {folder_path}")
        return sequences
        
    for file_path in fasta_files:
        basename = os.path.splitext(os.path.basename(file_path))[0]
        with open(file_path, "r") as file:
            sequence_data = []
            for line in file:
                line = line.strip()
                if not line.startswith(">"):  # Exclude headers
                    sequence_data.append(line)
            
            # Combine lines and store sequence
            sequences[basename] = "".join(sequence_data)
            
    return sequences

def generate_cgr(sequence, size=1000):
    """
    Generate the Chaos Game Representation (CGR) matrix for a DNA sequence.
    
    Parameters:
        sequence (str): DNA sequence string.
        size (int): The width and height of the CGR resolution grid.
        
    Returns:
        numpy.ndarray: 2D matrix containing the CGR frequency density.
    """
    x, y = 0.5, 0.5  # Start coordinate at center
    cgr_image = np.zeros((size, size))
    
    for nucleotide in sequence.upper():
        if nucleotide in CORNER_MAPPING:
            target_x, target_y = CORNER_MAPPING[nucleotide]
            x = (x + target_x) / 2
            y = (y + target_y) / 2
            
            # Convert continuous scale to pixel indices
            px_y = int(y * (size - 1))
            px_x = int(x * (size - 1))
            cgr_image[px_y, px_x] += 1
            
    return cgr_image

def compute_cgr_similarity(cgr_matrices):
    """
    Compute pairwise Cosine Similarity between CGR matrices of different species.
    
    Parameters:
        cgr_matrices (dict): Dictionary mapping species labels to CGR density matrices.
        
    Returns:
        tuple: (list of species names, 2D similarity matrix)
    """
    species_list = sorted(list(cgr_matrices.keys()))
    num_species = len(species_list)
    similarity_matrix = np.zeros((num_species, num_species))
    
    for i in range(num_species):
        for j in range(i, num_species):
            cgr1 = cgr_matrices[species_list[i]].flatten()
            cgr2 = cgr_matrices[species_list[j]].flatten()
            
            # Compute cosine similarity (1 - cosine distance)
            if np.any(cgr1) and np.any(cgr2):
                sim = 1.0 - cosine(cgr1, cgr2)
            else:
                sim = 0.0
                
            similarity_matrix[i, j] = sim
            similarity_matrix[j, i] = sim  # Symmetric assignment
            
    return species_list, similarity_matrix

def main():
    parser = argparse.ArgumentParser(description="Chaos Game Representation of Chloroplast Genomes")
    parser.add_argument("--data-dir", type=str, default="data/fasta_sequences",
                        help="Directory containing input FASTA files")
    parser.add_argument("--out-dir", type=str, default="results/cgr_outputs",
                        help="Directory to save generated outputs")
    parser.add_argument("--grid-size", type=int, default=1000,
                        help="Grid size for CGR resolution (default: 1000)")
    
    args = parser.parse_args()
    
    # Ensure output directory exists
    os.makedirs(args.out_dir, exist_ok=True)
    
    print(f"Loading sequences from: {args.data_dir}")
    sequences = load_fasta_manual(args.data_dir)
    print(f"Loaded {len(sequences)} sequences.")
    
    if not sequences:
        return
        
    print(f"Generating CGR matrices (resolution: {args.grid_size}x{args.grid_size})...")
    cgr_matrices = {}
    for name, seq in sequences.items():
        cgr_matrices[name] = generate_cgr(seq, size=args.grid_size)
        
        # Save individual CGR plot
        plt.figure(figsize=(6, 6))
        plt.imshow(np.log1p(cgr_matrices[name]), cmap='hot', interpolation='nearest')
        plt.title(f"CGR - {name}")
        plt.axis('off')
        plt.tight_layout()
        plt.savefig(os.path.join(args.out_dir, f"cgr_{name}.png"), dpi=150)
        plt.close()
        
    print("Computing similarity matrix...")
    species_list, similarity_matrix = compute_cgr_similarity(cgr_matrices)
    
    # Plot and save Similarity Heatmap
    plt.figure(figsize=(12, 10))
    sns.heatmap(similarity_matrix, xticklabels=species_list, yticklabels=species_list, 
                cmap='viridis', annot=False, fmt=".2f")
    plt.title("Chaos Game Representation (CGR) Cosine Similarity Matrix")
    plt.tight_layout()
    heatmap_path = os.path.join(args.out_dir, "cgr_similarity_heatmap.png")
    plt.savefig(heatmap_path, dpi=300)
    plt.close()
    
    # Save raw similarity matrix
    matrix_path = os.path.join(args.out_dir, "similarity_matrix.csv")
    with open(matrix_path, "w") as f:
        f.write("," + ",".join(species_list) + "\n")
        for i, name in enumerate(species_list):
            row_str = ",".join(map(str, similarity_matrix[i]))
            f.write(f"{name},{row_str}\n")
            
    print(f"Similarity matrix CSV saved to {matrix_path}")
    print(f"Heatmap saved to {heatmap_path}")
    print("Done!")

if __name__ == "__main__":
    main()
