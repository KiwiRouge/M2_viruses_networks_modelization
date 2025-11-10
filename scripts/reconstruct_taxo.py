#!/usr/bin/env python3
# filepath: /home/lea/Bureau/Projets/M2_viruses_networks_modelization/scripts/reconstruct_taxo.py

"""
Taxonomic Reconstruction 

This script reconstructs taxonomic lineages for virus hosts using NCBI taxonomy data.
It processes a genome file with host taxonomy IDs and adds complete taxonomic 
classification columns (species, genus, family, order, class, phylum, kingdom, domain).

Input: genomes_PHROG2_corrected.tsv, taxdump files (names.dmp, nodes.dmp)
Output: genomes_PHROG2_withTaxo.tsv
"""

from collections import defaultdict
import pandas as pd
import os

# Update paths to use new folder structure
INPUT_GENOMES = "../data/genomes_PHROG2.tsv"
TAXDUMP_NAMES = "../data/taxdump/names.dmp"
TAXDUMP_NODES = "../data/taxdump/nodes.dmp"
OUTPUT_FILE = "../results/genomes_PHROG2_withTaxo.tsv"

# Step 1: Initialize data structures for taxonomy information
print("Step 1: Loading NCBI taxonomy data...")

# Dictionary to store scientific names for each taxonomy ID
# Key: taxonomy_id (int), Value: scientific_name (str)
dict_taxid_names = defaultdict(list)

# Dictionary to store taxonomic hierarchy information
# Key: taxonomy_id (int), Value: dict with 'name', 'rank', 'parent' keys
dict_taxid_parent_rank = {}

# Step 2: Parse names.dmp file to extract scientific names
print("Step 2: Parsing taxonomy names...")

with open(TAXDUMP_NAMES, 'r') as names_file:
    for name in names_file:
        # Parse each line in the names file (tab-delimited with '|' separators)
        fields = name.rstrip('\t|\n').split('\t|\t')
        if len(fields) >= 4:
            tax_id = int(fields[0])      # Taxonomy ID
            name = fields[1]             # Taxonomic name
            name_class = fields[3]       # Name class (e.g., "scientific name")
            
            # Only store scientific names (not synonyms or common names)
            if name_class == "scientific name":
                dict_taxid_names[tax_id] = name

print(f"Loaded {len(dict_taxid_names)} scientific names")

# Step 3: Parse nodes.dmp file to extract taxonomic hierarchy
print("Step 3: Parsing taxonomy hierarchy...")

with open(TAXDUMP_NODES, 'r') as nodes_file:
    for node in nodes_file:
        # Parse each line in the nodes file
        fields = node.rstrip('\t|\n').split('\t|\t')

        if len(fields) >= 3:
            tax_id = int(fields[0])           # Current taxonomy ID
            parent_tax_id = int(fields[1])    # Parent taxonomy ID
            id_rank = fields[2]               # Taxonomic rank (e.g., species, genus)
            id_name = dict_taxid_names.get(tax_id, "unknown")
            
            # Store hierarchy information for this taxonomy ID
            dict_taxid_parent_rank[tax_id] = {
                'name': id_name,
                'rank': id_rank,
                'parent': parent_tax_id
            }

print(f"Loaded {len(dict_taxid_parent_rank)} taxonomy nodes")

def get_taxonomy(taxid):
    """
    Reconstruct complete taxonomic lineage for a given taxonomy ID.
    
    Args:
        taxid (int): NCBI taxonomy ID
        
    Returns:
        list: List of tuples (taxid, name, rank) from specific to general
    """
    taxonomy = []
    current_taxid = int(taxid)

    # Traverse up the taxonomic tree until reaching root (taxid = 1)
    while current_taxid != 1:  # 1 is the root taxonomy ID
        # Check if current taxonomy ID exists in our data
        if current_taxid not in dict_taxid_parent_rank:
            print(f"Warning: taxid {current_taxid} not found in nodes")
            break

        if current_taxid not in dict_taxid_names:
            print(f"Warning: taxid {current_taxid} not found in names")
            break
        else:
            name = dict_taxid_names[current_taxid]
        
        # Get rank information for current taxonomy ID
        rank = dict_taxid_parent_rank[current_taxid]['rank']
        taxonomy.append((current_taxid, name, rank))

        # Move to parent taxonomy ID
        current_taxid = dict_taxid_parent_rank[current_taxid]['parent']

        # Detect circular references (should not happen in valid taxonomy)
        if current_taxid == int(taxid):
            print(f"Warning: Circular reference detected for taxid {taxid}")
            break
    
    return taxonomy

def host_lineage(genome_file):
    """
    Extract lineage information for all unique host taxonomy IDs in genome file.
    
    Args:
        genome_file (str): Path to genome file with hostTaxonId column
        
    Returns:
        dict: Mapping of taxonomy IDs to their complete lineages
    """
    # Read the genome file
    df = pd.read_csv(genome_file, sep="\t")

    # Dictionary to cache lineage information
    taxid_to_lineage = {}

    # Process each unique host taxonomy ID
    for taxid in df['hostTaxonId'].unique():
        if taxid == 'unspecified':
            break
        else:
            taxid = int(taxid)
            # Get complete taxonomic lineage for this taxonomy ID
            taxid_to_lineage[taxid] = get_taxonomy(taxid)

    return taxid_to_lineage

# Main execution block
if __name__ == "__main__":
    print("Step 4: Processing genome file and adding taxonomic information...")
    
    # Remove existing output file if it exists
    if os.path.exists(OUTPUT_FILE):
        os.remove(OUTPUT_FILE)

    # Define taxonomic ranks to add as new columns (from specific to general)
    ranks = ['species', 'genus', 'family', 'order', 'class', 'phylum', 'kingdom', 'domain']

    # Process the input genome file line by line
    with open(INPUT_GENOMES, 'r') as phage_tsv:
        line_count = 0
        
        for line in phage_tsv:
            line_count += 1
            # Parse each line of the input file
            line = line.rstrip('\n').split('\t')
            
            # Extract host taxonomy ID from column 22 (0-indexed)
            if line[22].isdigit():  # Check if hostTaxonId is a valid number
                host_tax_id = line[22]
            else:
                host_tax_id = 'unspecified'

            # Append taxonomic information to each line and write to output file
            with open(OUTPUT_FILE, 'a') as new_phage_tsv:
                lineage_dict = {}
                
                # Handle header line - add new column names
                if line[0] == 'genomeId':
                    for rank in ranks:
                        line.append(rank)
                    new_phage_tsv.write('\t'.join(line) + '\n')
                
                # Handle lines with unspecified host taxonomy
                elif host_tax_id == 'unspecified':
                    for rank in ranks:
                        line.append('unclassified')
                    new_phage_tsv.write('\t'.join(line) + '\n')

                # Handle lines with valid host taxonomy ID
                else:
                    # Get complete taxonomic lineage for this host
                    taxo = get_taxonomy(host_tax_id)

                    # Initialize all ranks as 'unclassified'
                    for rank in ranks:
                        lineage_dict[rank] = 'unclassified'

                    # Fill in available taxonomic information
                    for tpl in taxo:
                        if tpl[2] in lineage_dict:  # tpl[2] is the rank
                            lineage_dict[tpl[2]] = tpl[1]  # tpl[1] is the name

                    # Append taxonomic information to the line
                    for rank in ranks:
                        line.append(lineage_dict[rank])

                    # Write the complete line with taxonomic information
                    new_phage_tsv.write('\t'.join(line) + '\n')
                    line = []
            
            # Progress indicator
            if line_count % 1000 == 0:
                print(f"Processed {line_count} lines...")

    print(f"Completed! Processed {line_count} lines total")
    print(f"Output file: {OUTPUT_FILE}")



