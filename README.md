# Code Repository
This repository contains the R codes and data files used to generate the figures in the manuscript "Increased Gut Microbial Diversity in Healthy Agers is Linked to Weakened Host-Mediated Selection"

> Authors: Nivedhitha Ulaganathan, Deepak K. Saini*, Narendra M. Dixit* (manuscript submitted, 2026)


### Overview

In this study, we analysed trends in alpha diversity and selection strengths for three independent cohorts (named 1, 2F and 2M). The input files and R scripts are organized by cohort. Each folder (`1`, `2F` and `2M`) contains files pertaining to the corresponding cohort. The files present in each folder are as follows: 

1. <small>**Abundance table :**</small> A QIIME2 output artifact containing ASV abundances for all samples in the cohort 
2. <small>**Sample metadata :**<small> Metadata file used to identify the `MouseID` and `Age` corresponding to each sample 
3. <small>**Phylogenetic tree :**<small> A QIIME2 output artifact that holds a rooted phylogenetic tree of all ASVs present in the cohort 
4. <small>**Taxonomy file :**<small> A QIIME2 output artifact that assigns a taxonomic lineage to each ASV 
5. <small>**Higher-level process mapping :**<small> A mapping file that links each MetaCyc pathway predicted by PICRUSt2 to a higher-level MetaCyc process 
6. <small>**Analysis pipeline :**<small> An R script (`RCode.R`) containing the complete analysis pipeline 

Note that folder `2F` has been subdivided into two - `WO_Outlier` and `W_Outlier`. The former contains the files pertaining to the analysis of cohort 2F without the outlier (mouse 17). The latter contains the files pertaining to the identification of the outlier. Aside from these folders, two additional scripts are uploaded in the repository - `RCode_Diversity_Selection_Divergence.R` and `RCode_Pathways.R`. 

* `RCode_Diversity_Selection_Divergence.R` looks at relative changes in cohort-level diversity and selection strength as well as temporal variability in mice belonging to cohort 2F and 2M.
* `RCode_Pathways.R` looks at pathways unique to supressed population (P<sub>sup</sub>) in cohort 1 and 2F and maps them to higher level MetaCyc pathways.  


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
├── LICENSE 
└── README.md
```
