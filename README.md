# Code Repository
This repository contains the R codes and data files used to generate the figures in the manuscript "Increased Gut Microbial Diversity in Healthy Agers is Linked to Weakened Host-Mediated Selection"

> Authors: Nivedhitha Ulaganathan, Deepak K. Saini*, Narendra M. Dixit* (manuscript submitted, 2026)


### Overview

Analysis ..


### Repository structure

```text
.
├── 1/
│   ├── LTS-filtered-table.qza                          # Abundance table
│   ├── LTS-metadata_cage.csv                           # Sample metadata
│   ├── LTS-rep-seqs_filtered_rooted-tree.qza           # Phylogenetic tree
│   ├── silva-138-LTS.qza                               # Taxonomy file
│   ├── MetaCyc_pathway_map.RData                       # Higher-level process mapping 
│   └── RCode.R                                         # Analysis pipeline
│
├── 2F/
│   ├── WO_Outlier/
│   │   ├── ftable.qza                                  # Abundance table
│   │   ├── Metadata_Kawamoto.txt                       # Sample metadata
│   │   ├── frooted-tree.qza                            # Phylogenetic tree
│   │   ├── ftaxonomy.qza                               # Taxonomy file
│   │   ├── MetaCyc_pathway_map.RData                   # Higher-level process mapping
│   │   └── RCode.R                                     # Analysis pipeline
│   │
│   └── W_Outlier/
│       ├── ftable.qza                                  # Abundance table
│       ├── Metadata_Kawamoto.txt                       # Sample metadata
│       ├── frooted-tree.qza                            # Phylogenetic tree
│       ├── ftaxonomy.qza                               # Taxonomy file
│       └── RCode.R                                     # Analysis pipeline
│
├── 2M/
│    ├── ftable.qza                                     # Abundance table
│    ├── Metadata_Kawamoto.txt                          # Sample metadata
│    ├── frooted-tree.qza                               # Phylogenetic tree
│    ├── ftaxonomy.qza                                  # Taxonomy file
│    └── RCode.R                                        # Analysis pipeline
│
├── RCode_Diversity_Selection_Divergence.R              # Cross-cohort analysis pipeline
├── RCode_Pathways.R                                    # Community-level pathway analysis
└── README.md
```
