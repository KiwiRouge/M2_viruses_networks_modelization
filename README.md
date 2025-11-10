# M2 Viruses Networks Modelization

## Description

This project analyzes viral genomes and their protein clusters to understand evolutionary relationships and functional organization. It processes PHROG database information to create network models that reveal patterns in viral genome architecture and protein family distributions across different taxonomic groups.
This is an academic project for M2 studies. 

Key features:
- Virus cluster matrix generation and analysis
- Protein cluster network modeling
- Taxonomic reconstruction and classification
- Fluidity analysis of viral genomes
- Network visualization and statistical analysis

## Project Structure

```
├── README.md                        # Project documentation
├── data/                            # Input data files
│   ├── genomes_PHROG2.tsv          # Original viral genome dataset
│   ├── genomes_PHROG2_corrected.tsv # Corrected viral genome data
│   ├── proteins_PHROG2.tsv         # Individual protein data
│   ├── protein_clusters_PHROG2.tsv # Protein cluster annotations
│   └── taxdump/                    # NCBI taxonomy database files
│       ├── names.dmp               # Taxonomy names
│       ├── nodes.dmp               # Taxonomy nodes
│       └── readme.txt              # Taxdump documentation
├── scripts/                        # Analysis scripts
│   ├── reconstruct_taxo.py         # Taxonomic reconstruction script
│   ├── virus_cluster_matrix.py     # Cluster matrix generation
│   ├── virus_fluidity.py           # Genome fluidity calculator
│   └── ScriptsR_projet_graph_M225.qmd # R analysis and visualization
└── results/                        # Output files
    ├── genomes_PHROG2_withTaxo.tsv  # Genome data with taxonomic information
    ├── virus_cluster_matrix.tsv     # Generated cluster similarity matrix
    ├── virus_fluidity.tsv           # Genome fluidity analysis results
    └── ScriptsR_projet_graph_M225.html # Generated analysis report
```

## Installation

### Requirements
- Python 3.7+
- R 4.0+ (for visualization scripts)
- Required Python packages:
  ```bash
  pandas
  numpy
  networkx
  scipy
  matplotlib
  seaborn
  ```
- Required R packages:
  ```r
  ggplot2
  dplyr
  igraph
  tidyverse
  ```

### Setup
1. Clone or download the project files
2. Install Python dependencies:
   ```bash
   pip install pandas numpy networkx scipy matplotlib seaborn
   ```
3. Install R dependencies:
   ```r
   install.packages(c("ggplot2", "dplyr", "igraph", "tidyverse"))
   ```

## Usage

### Basic Analysis Pipeline

1. **Taxonomic Reconstruction**
   ```bash
   python reconstruct_taxo.py
   ```
   This script processes the genome data and adds taxonomic classifications.

2. **Generate Virus Cluster Matrix**
   ```bash
   python virus_cluster_matrix.py
   ```
   Creates a similarity matrix based on shared protein clusters between viruses.

3. **Calculate Genome Fluidity**
   ```bash
   python virus_fluidity.py
   ```
   Analyzes the fluidity (gene content variability) of viral genomes.

4. **Network Analysis and Visualization**
   Open and run the R Quarto document:
   ```bash
   quarto render ScriptsR_projet_graph_M225.qmd
   ```

### Data Files Description

- **genomes_PHROG2.tsv**: Contains viral genome identifiers and basic metadata
- **proteins_PHROG2.tsv**: Individual protein sequences and annotations
- **protein_clusters_PHROG2.tsv**: PHROG cluster assignments for proteins
- **genomes_PHROG2_withTaxo.tsv**: Genomes with added taxonomic information
- **virus_cluster_matrix.tsv**: Pairwise similarity matrix between viruses
- **virus_fluidity.tsv**: Fluidity scores and statistics

## Methods

The project implements several key analyses:

1. **Network Construction**: Creates bipartite and projection networks from virus-protein cluster relationships
2. **Taxonomic Integration**: Maps viral genomes to NCBI taxonomy using the taxdump database
3. **Fluidity Analysis**: Calculates genome fluidity as a measure of genetic diversity
4. **Cluster Analysis**: Identifies communities and modules in virus networks
5. **Statistical Modeling**: Applies graph theory metrics to understand network properties

## Results

The analysis generates:
- Interactive network visualizations
- Taxonomic distribution plots
- Fluidity correlation analyses
- Community detection results
- Statistical summaries of network properties

## References

- PHROG Database: [Prokaryotic Virus Host Range and Organization of Genomes](https://phrogs.lmge.uca.fr/)
- NCBI Taxonomy: [https://www.ncbi.nlm.nih.gov/taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy)

## Acknowledgments

This project uses data from the PHROG database and NCBI taxonomy. 
