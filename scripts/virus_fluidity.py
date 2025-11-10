#!/usr/bin/env python3
# filepath: /home/lea/Bureau/Projets/M2_viruses_networks_modelization/scripts/virus_fluidity.py

"""
Virus Genomic Fluidity Calculation

This script calculates genomic fluidity between viruses based on shared protein clusters.
Genomic fluidity measures the similarity between virus genomes by comparing their
protein cluster compositions.

Formula: fluidity = ((Mi + Mj) - (Ui + Uj)) * 100 / (Mi + Mj)
Where:
- Mi, Mj = number of clusters in virus i and j
- Ui, Uj = number of unique clusters in virus i and j
"""

from collections import defaultdict
import os

# Reference virus for initial comparison
my_virus = 'G3538'

INPUT_GENOMES = "../data/genomes_PHROG2_withTaxo.tsv"
INPUT_CLUSTERS = "../data/protein_clusters_PHROG2.tsv"
OUTPUT_FLUIDITY = "../results/virus_fluidity.tsv"

# Alternative input path if taxonomic reconstruction hasn't been run yet
if not os.path.exists(INPUT_GENOMES):
    INPUT_GENOMES = "../data/genomes_PHROG2_corrected.tsv"

# Parse protein cluster file and build virus-cluster mapping

# Dictionary to store list of cluster IDs for each virus
# Key: virus_id, Value: list of cluster_ids
with open(INPUT_CLUSTERS, 'r') as cluster_file:
    dico_virusID_clusterID = defaultdict(list)
    
    for line in cluster_file:
        # Parse each line of the cluster file
        line = line.rstrip('\n').split('\t')
        
        # Extract virus ID from protein identifier (format: virusID_proteinNumber)
        virus_id = line[0].split('_')[0]
        prot_nb = line[0].split('_')[1]  # protein number within virus
        cluster_id = line[-1]           # cluster ID (last column)
        
        # Add cluster to virus's cluster list (avoid duplicates)
        if cluster_id not in dico_virusID_clusterID[virus_id]:
            dico_virusID_clusterID[virus_id].append(cluster_id)

# Debug: Print number of clusters for a specific virus
print(f"Number of clusters in virus G1738: {len(dico_virusID_clusterID['G1738'])}")

# Calculate shared clusters between reference virus and all other viruses

# Dictionary to store number of shared clusters with reference virus
# Key: virus_id, Value: number of shared clusters with my_virus
dico_virusID_nbSharedClusters = defaultdict(int)

for virusID in dico_virusID_clusterID:
    # Calculate intersection of cluster sets using set operations
    # This gives us the number of clusters shared between my_virus and virusID
    nb_shared_clusters = len(
        set(dico_virusID_clusterID[my_virus]) & 
        set(dico_virusID_clusterID[virusID])
    )
    dico_virusID_nbSharedClusters[virusID] = nb_shared_clusters

# Debug: Print shared clusters for a specific virus
print(f"Shared clusters between {my_virus} and G1738: {dico_virusID_nbSharedClusters['G1738']}")

# Calculate genomic fluidity between reference virus and all others


# Dictionary to store genomic fluidity scores
# Key: virus_id, Value: fluidity score (0-100)
dico_virusID_genomicFluidity = defaultdict(float)

for virusID in dico_virusID_clusterID:
    # Get total number of clusters in each virus
    Mi = len(dico_virusID_clusterID[my_virus])  # clusters in reference virus
    Mj = len(dico_virusID_clusterID[virusID])   # clusters in comparison virus
    
    # Calculate number of unique (non-shared) clusters in each virus
    Ui = Mi - dico_virusID_nbSharedClusters[virusID]  # unique to reference virus
    Uj = Mj - dico_virusID_nbSharedClusters[virusID]  # unique to comparison virus
    
    # Calculate genomic fluidity as percentage
    # High fluidity = high similarity (many shared clusters)
    # Low fluidity = low similarity (few shared clusters)
    genomic_fluidity = ((Mi + Mj) - (Ui + Uj)) * 100 / (Mi + Mj)
    
    # Store rounded fluidity score
    dico_virusID_genomicFluidity[virusID] = round(genomic_fluidity, 1)

# Select top 100 most similar viruses to reference virus


# Sort viruses by genomic fluidity (descending) and take top 101 (including reference)
list_100_viruses = list(sorted(
    dico_virusID_genomicFluidity.items(), 
    key=lambda item: item[1], 
    reverse=True
)[:101])

print(f"Selected {len(list_100_viruses)} viruses for pairwise comparison")

# Calculate pairwise genomic fluidity for all virus pairs

# Write pairwise fluidity scores to output file
with open(OUTPUT_FLUIDITY, 'w') as output_file:
    comparison_count = 0
    
    # Compare each virus pair
    for virus1 in list_100_viruses:
        for virus2 in list_100_viruses:
            # Skip self-comparison
            if virus1 != virus2:
                # Calculate fluidity only once per pair (avoid duplicates)
                # Only calculate if virus1 appears before virus2 in the sorted list
                if list_100_viruses.index(virus1) < list_100_viruses.index(virus2):
                    # Get cluster counts for both viruses
                    Mi = len(dico_virusID_clusterID[virus1[0]])  # virus1[0] is the virus ID
                    Mj = len(dico_virusID_clusterID[virus2[0]])  # virus2[0] is the virus ID
                    
                    # Calculate shared clusters between the two viruses
                    nb_shared_clusters = len(
                        set(dico_virusID_clusterID[virus1[0]]) & 
                        set(dico_virusID_clusterID[virus2[0]])
                    )
                    
                    # Calculate unique clusters for each virus
                    Ui = Mi - nb_shared_clusters  # unique to virus1
                    Uj = Mj - nb_shared_clusters  # unique to virus2
                    
                    # Calculate genomic fluidity between the pair
                    genomic_fluidity = ((Mi + Mj) - (Ui + Uj)) * 100 / (Mi + Mj)
                    
                    # Write result to file: virus1_id, virus2_id, fluidity_score
                    output_file.write(
                        f"{virus1[0]}\t{virus2[0]}\t{round(genomic_fluidity, 1)}\n"
                    )
                    comparison_count += 1

print(f"Completed! Wrote {comparison_count} pairwise comparisons to virus_fluidity.tsv")


