# Code Repository
This repository contains the R codes and data files used to generate the figures in the manuscript "Increased Gut Microbial Diversity in Healthy Agers is Linked to Weakened Host-Mediated Selection"

> Authors: Nivedhitha Ulaganathan, Deepak K. Saini*, Narendra M. Dixit* (manuscript submitted, 2026)


### Overview

In this study, we analysed trends in alpha diversity and selection strengths for three independent cohorts (which we call 1, 2F and 2M). To perform this analysis on any cohort, four input files were required:
1. ASV abundance table for all samples in the cohort 
2. Sample metadata (Mouse ID and Age)
3. A rooted phylogenetic tree of all the asvs in the sample
4. A taxonomy file
5. Additionally, if PICRUSt2 analysis was performed to predict functional capacity, a higher-level process mapping file to map the identified pathways to higher-level MetaCyc processes

These input files and the script (RCode.R) for the complete analysis pipeline for each cohort is present in the folders below. Folder 2F has been subdivided into two folders - WO_Outlier and W_Outlier. The former contains the files pertaining to the analysis of cohort 2F after the outlier (mouse 17) was removed. The latter contains the files pertaining to the identification of the outlier. 

Aside from these folders, two additional scripts are uploaded in the repository. RCode_Diversity_Selection_Divergence.R uses the output from the analysis of all three cohorts to look at correlations between relative changes in cohort-level diversity and selection strength. As well as the temporal variations in mice belonging to cohort 2F and 2M. Input files for this script ("Diversity_1.csv", "Diversity_2F.csv", "Diversity_2M.csv", "Selection_Strength_1.csv", "Selection_Strength_2F.csv", "Selection_Strength_2M.csv", "Divergence_2F.csv" and "Divergence_2M.csv") are produced in the analysis pipeline of the three cohorts. RCode_Pathways looks at pathways unique to Psup populations in cohort 1 and 2F and maps them to higher level MetaCyc pathways.  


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
