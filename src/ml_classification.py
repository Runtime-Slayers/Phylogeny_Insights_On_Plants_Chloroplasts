#!/usr/bin/env python3
"""
Machine Learning-Based Sequence Classification and Clustering for Chloroplast Genomes.
This script performs supervised classification (Random Forest) and unsupervised 
clustering (KMeans, Hierarchical/Agglomerative) on chloroplast DNA barcode sequences.
It evaluates clustering precision/recall/F1-scores and visualizes relations as a network.
"""

import os
import glob
import argparse
import numpy as np
import matplotlib.pyplot as plt
import networkx as nx
from Bio import SeqIO
from sklearn.cluster import KMeans, AgglomerativeClustering
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import precision_score, recall_score, f1_score

# Default species-to-family mapping from experimental notebook
DEFAULT_SPECIES_MAPPING = {
    "sequence (46).fasta": ("Nekemias grossedentata", "Vitaceae"),
    "sequence (45).fasta": ("Sarcandra glabra", "Chloranthaceae"),
    "sequence (44).fasta": ("Sarcandra glabra", "Chloranthaceae"),
    "sequence (43).fasta": ("Scutellaria yunnanensis", "Lamiaceae"),
    "sequence (42).fasta": ("Scutellaria rehderiana", "Lamiaceae"),
    "sequence (41).fasta": ("Scutellaria kingiana", "Lamiaceae"),
    "sequence (40).fasta": ("Scutellaria insignis", "Lamiaceae"),
    "sequence (39).fasta": ("Scutellaria forresti", "Lamiaceae"),
    "sequence (38).fasta": ("Scutellaria amoena", "Lamiaceae"),
    "sequence (37).fasta": ("Taraxacum kok-saghyz cultivar", "Asteraceae"),
    "sequence (36).fasta": ("Bienertia sinuspersici", "Amaranthaceae"),
    "sequence (35).fasta": ("Arthrobacter", "Micrococcaceae"),
    "sequence (34).fasta": ("Matricaria chamomilla", "Asteraceae"),
    "sequence (15).fasta": ("Solanum tuberosum", "Solanaceae"),
    "sequence (14).fasta": ("Achillea setacea × Achillea collina clone", "Asteraceae"),
    "sequence (13).fasta": ("Elettaria cardamomum", "Zingiberaceae"),
    "sequence (12).fasta": ("Curcuma amada", "Zingiberaceae"),
    "sequence (11).fasta": ("Alpinia galanga", "Zingiberaceae"),
    "sequence (10).fasta": ("Curcuma longa", "Zingiberaceae"),
    "sequence (9).fasta": ("Zingiber officinale", "Zingiberaceae"),
    "sequence (8).fasta": ("Origanum vulgare", "Lamiaceae"),
    "sequence (7).fasta": ("Lavandula angustifolia", "Lamiaceae"),
    "sequence (6).fasta": ("Salvia rosmarinus", "Lamiaceae"),
    "sequence (5).fasta": ("Mentha spicata", "Lamiaceae"),
    "sequence (4).fasta": ("Ocimum tenuiflorum", "Lamiaceae")
}

def load_fasta_sequences(fasta_files, species_mapping):
    """
    Parses FASTA files, extracts raw sequences, and maps files to taxonomic labels.
    """
    sequences = []
    species_labels = []
    families = []
    
    for file_path in fasta_files:
        basename = os.path.basename(file_path)
        # Parse the sequence record
        for record in SeqIO.parse(file_path, "fasta"):
            sequences.append(str(record.seq))
            species, family = species_mapping.get(basename, (basename, "Unknown"))
            species_labels.append(species)
            families.append(family)
            
    return sequences, species_labels, families

def sequence_to_numeric(seq):
    """
    Maps nucleotides A, T, G, C to numeric features (1, 2, 3, 4) respectively.
    """
    mapping = {"A": 1, "T": 2, "G": 3, "C": 4}
    return [mapping.get(base, 0) for base in seq.upper()]

def pad_sequences(numeric_seqs):
    """
    Pads numeric sequences with zeros to matches the maximum length for matrix operations.
    """
    max_len = max(len(seq) for seq in numeric_seqs)
    padded = np.array([seq + [0] * (max_len - len(seq)) for seq in numeric_seqs])
    return padded

def visualize_cluster_tree(labels, cluster_labels, out_path):
    """
    Creates a simple Graph-based Network layout of species grouping results.
    """
    G = nx.Graph()
    for i, label in enumerate(labels):
        G.add_node(label, cluster=cluster_labels[i])
        if i > 0 and cluster_labels[i] == cluster_labels[i-1]:
            G.add_edge(labels[i-1], labels[i])
            
    plt.figure(figsize=(12, 8))
    # Color nodes by cluster ID
    pos = nx.spring_layout(G, seed=42)
    colors = [cluster_labels[list(G.nodes()).index(node)] for node in G.nodes()]
    
    nx.draw_networkx_nodes(G, pos, node_size=500, node_color=colors, cmap=plt.cm.rainbow)
    nx.draw_networkx_edges(G, pos, width=1.0, alpha=0.5)
    nx.draw_networkx_labels(G, pos, font_size=8, font_family="sans-serif")
    
    plt.title("Phylogenetic Network Map of Sequence Clusters")
    plt.axis("off")
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()

def main():
    parser = argparse.ArgumentParser(description="Machine Learning Analysis of Chloroplast Sequences")
    parser.add_argument("--data-dir", type=str, default="data/fasta_sequences",
                        help="Directory containing fasta sequences")
    parser.add_argument("--out-dir", type=str, default="results/ml_outputs",
                        help="Directory to save classification and network plots")
    parser.add_argument("--n-clusters", type=int, default=5,
                        help="Number of clusters for KMeans/Hierarchical (default: 5)")
    args = parser.parse_args()
    
    os.makedirs(args.out_dir, exist_ok=True)
    
    # Identify target files
    fasta_files = sorted(glob.glob(os.path.join(args.data_dir, "*.fasta")))
    if not fasta_files:
        print(f"Error: No .fasta files found in {args.data_dir}")
        return
        
    print(f"Loading {len(fasta_files)} sequences...")
    sequences, species, families = load_fasta_sequences(fasta_files, DEFAULT_SPECIES_MAPPING)
    
    # Feature extraction
    print("Extracting features (numeric conversion & padding)...")
    X_numeric = [sequence_to_numeric(seq) for seq in sequences]
    X_padded = pad_sequences(X_numeric)
    
    # Unsupervised Clustering
    print(f"Running KMeans (k={args.n_clusters})...")
    kmeans = KMeans(n_clusters=args.n_clusters, random_state=42, n_init=10)
    kmeans_labels = kmeans.fit_predict(X_padded)
    
    print(f"Running Agglomerative Clustering (n={args.n_clusters})...")
    agg_clustering = AgglomerativeClustering(n_clusters=args.n_clusters)
    agg_labels = agg_clustering.fit_predict(X_padded)
    
    # Supervised Learning
    print("Running Supervised Random Forest Classifier...")
    # Using species labels as target classes
    unique_species = list(set(species))
    if len(unique_species) < 2:
        print("Not enough unique species labels to train a classifier. Skipping Random Forest.")
        supervised_results = "N/A"
    else:
        # Split data
        X_train, X_test, y_train, y_test = train_test_split(
            X_padded, species, test_size=0.2, random_state=42
        )
        clf = RandomForestClassifier(n_estimators=100, random_state=42)
        clf.fit(X_train, y_train)
        y_pred = clf.predict(X_test)
        
        supervised_precision = precision_score(y_test, y_pred, average='macro', zero_division=1)
        supervised_recall = recall_score(y_test, y_pred, average='macro', zero_division=1)
        supervised_f1 = f1_score(y_test, y_pred, average='macro', zero_division=1)
        supervised_results = f"Precision: {supervised_precision:.4f}, Recall: {supervised_recall:.4f}, F1-Score: {supervised_f1:.4f}"
        
    # Unsupervised evaluations (using family/species labels as pseudo-ground-truth mapping)
    kmeans_precision = precision_score(species, [str(x) for x in kmeans_labels], average='macro', zero_division=1)
    kmeans_recall = recall_score(species, [str(x) for x in kmeans_labels], average='macro', zero_division=1)
    kmeans_f1 = f1_score(species, [str(x) for x in kmeans_labels], average='macro', zero_division=1)
    
    agg_precision = precision_score(species, [str(x) for x in agg_labels], average='macro', zero_division=1)
    agg_recall = recall_score(species, [str(x) for x in agg_labels], average='macro', zero_division=1)
    agg_f1 = f1_score(species, [str(x) for x in agg_labels], average='macro', zero_division=1)
    
    # Print results
    print("\n" + "="*50)
    print("CLASSIFICATION & CLUSTERING PERFORMANCE")
    print("="*50)
    print(f"Supervised RF:      {supervised_results}")
    print(f"KMeans (k={args.n_clusters}):     Precision: {kmeans_precision:.4f}, Recall: {kmeans_recall:.4f}, F1-Score: {kmeans_f1:.4f}")
    print(f"Agglomerative:      Precision: {agg_precision:.4f}, Recall: {agg_recall:.4f}, F1-Score: {agg_f1:.4f}")
    print("="*50 + "\n")
    
    # Save network diagram
    net_path = os.path.join(args.out_dir, "phylogeny_network_map.png")
    print(f"Plotting phylogenetic network diagram to {net_path}...")
    visualize_cluster_tree(species, kmeans_labels, net_path)
    
    print("Done!")

if __name__ == "__main__":
    main()
