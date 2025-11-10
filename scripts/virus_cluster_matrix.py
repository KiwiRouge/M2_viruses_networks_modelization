#!/usr/bin/env python3
# filepath: /home/lea/Bureau/Projets/M2_viruses_networks_modelization/scripts/virus_cluster_matrix.py

"""
Virus-Cluster Matrix Generation

This script creates a matrix showing the relationship between viruses and protein clusters.
The matrix is used for bipartite graph analysis where rows represent viruses and 
columns represent orthologous groups (protein clusters).

Input: virus_fluidity.tsv, protein_clusters_PHROG2.tsv
Output: virus_cluster_matrix.tsv
"""

import pandas as pd
from collections import defaultdict


INPUT_CLUSTERS = "../data/protein_clusters_PHROG2.tsv"
INPUT_FLUIDITY = "../results/virus_fluidity.tsv"
OUTPUT_MATRIX = "../results/virus_cluster_matrix.tsv"

# Extract virus IDs from fluidity analysis results

with open(INPUT_FLUIDITY, 'r') as virus_file:
    # Set to store unique virus IDs from the fluidity analysis
    viruses = set()
    
    for line in virus_file:
        # Parse each line of the fluidity file
        line = line.rstrip('\n').split('\t')
        
        # Add both virus IDs from each pairwise comparison
        viruses.add(line[0])  # First virus in the pair
        viruses.add(line[1])  # Second virus in the pair

print(f"Found {len(viruses)} unique viruses from fluidity analysis")

# Build cluster-virus frequency matrix

with open(INPUT_CLUSTERS, 'r') as cluster_file:
    # Nested dictionary: outer key = cluster_id, inner key = virus_id, value = frequency
    # This stores how many proteins from each virus belong to each cluster
    dico_clusterID_virusIDfreq = defaultdict(lambda: defaultdict(int))
    
    for line in cluster_file:
        # Parse each line of the protein cluster file
        line = line.rstrip('\n').split('\t')
        
        # Extract virus ID from protein identifier (format: virusID_proteinNumber)
        virus_id = line[0].split('_')[0]
        cluster_id = line[-1]  # Cluster ID is in the last column
        
        # Only process viruses that were included in the fluidity analysis
        if virus_id in viruses:
            # Increment the count of proteins from this virus in this cluster
            dico_clusterID_virusIDfreq[cluster_id][virus_id] += 1

print(f"Processed protein-cluster associations for {len(dico_clusterID_virusIDfreq)} clusters")

# Filter clusters to keep only those present in multiple viruses

# Keep only clusters that are present in at least 2 viruses
# This removes singleton clusters that are specific to only one virus
dico_clusterID_virusIDfreq_filtered = {
    cluster_id: virus_freq_dict 
    for cluster_id, virus_freq_dict in dico_clusterID_virusIDfreq.items() 
    if len(virus_freq_dict) >= 2  # At least 2 viruses must have this cluster
}

print(f"Retained {len(dico_clusterID_virusIDfreq_filtered)} clusters after filtering")

# Create and save the virus-cluster matrix

# Create a DataFrame from the nested dictionary
# Rows = viruses, Columns = clusters, Values = frequency of cluster in virus
df = pd.DataFrame.from_dict(
    dico_clusterID_virusIDfreq_filtered, 
    orient='columns'    # Clusters as columns
).fillna(0).astype(int)  # Fill missing values with 0 and convert to integers

# Set the index name for clarity
df.index.name = 'Virus_ID'

# Reset index to make Virus_ID a regular column
df.reset_index(inplace=True)

# Save the matrix to a tab-separated file
df.to_csv(OUTPUT_MATRIX, sep='\t', index=False)

print(f"Matrix saved with shape: {df.shape} (rows: viruses, columns: clusters)")
print(f"Output file: {OUTPUT_MATRIX}")
