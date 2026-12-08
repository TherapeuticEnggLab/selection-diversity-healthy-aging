# The qza files for the longitudinal study (Seedorf Lab) have been downloaded from their github
# page (https://github.com/alow711/Seedorf_lab-Host-age-prediction/tree/main/Qiime2-Longitudinal_study).

#Set working directory to active file location
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# loading required libraries
library(iCAMP)
library(qiime2R)
library(readr)
library(ape)
library(vegan)
library(tidyverse)
library(dplyr)
library(openxlsx)
library(phyloseq)
library(ggplot2)
library(reshape2)
library(gridExtra)
library(ggpmisc)
library(ggsignif) 
library(patchwork)
library(svglite)
library(biomformat)
library(cowplot)
library(grid)
library(broom)
library(scales)
library(stringr)
library(tibble)
library(ComplexHeatmap)
library(circlize)


# Import required files (community matrix, metadata, phylogenetic tree, taxonomic information)
comm_raw <- read_qza("LTS-filtered-table.qza")$data
tree_raw <- read_qza("LTS-rep-seqs_filtered_rooted-tree.qza")$data
meta_raw <- read.csv("LTS-metadata_cage.csv", header = TRUE, row.names = 1, check.names = FALSE)
tax_raw <- read_qza("silva-138-LTS.qza")$data


#Select required columns from metadata
meta_raw <- select(meta_raw,c("Age_wk","mouse","Cage"))
meta_raw$Age_mo <- meta_raw$Age_wk *12/52
meta_raw$'SampleID' <- row.names(meta_raw)


##
##
##  Shannon Diversity Calculations
##
##


# Filtering samples from middle age to old age (6 Mo - 24 Mo)
timepoints = c(27,30,34,38,43,47,52,56,60,64,69,73,77,82,86,91,95,99,104)
meta.s <- meta_raw[meta_raw$Age_wk %in% timepoints, ]
comm.s <- comm_raw[,row.names(meta.s)]

# Make a phyloseq object with community matrix and metadata
ps.s <- phyloseq(otu_table(as.matrix(comm.s),taxa_are_rows = TRUE), sample_data(meta.s))

# Estimate Shannon diversity
shan <- estimate_richness(ps.s, measures = "Shannon") %>% rownames_to_column("SampleID")
shan_meta <- left_join(shan, meta.s, by = "SampleID")

##
## Plotting results (Figure 1A)
##

# Export Raw data
write.csv(shan_meta, "Fig1A_Shannon.csv")
#shan_meta <- read.csv("Fig1A_Shannon.csv", header = TRUE, row.names = 1, check.names = FALSE)

# Student t test between Young (6+12) Mo and and old (18+24) Mo diversity values
shan_meta_sig <- shan_meta[round(shan_meta$Age_mo) %in% c(6,12,18,24) & shan_meta$mouse < 16,c("Shannon","mouse","Age_mo")] %>% pivot_wider(names_from = Age_mo, values_from = Shannon)
shan_meta_sig$Young <- (shan_meta_sig$`6.23076923076923`+ shan_meta_sig$`12`)/2
shan_meta_sig$Old <- (shan_meta_sig$`17.7692307692308` + shan_meta_sig$`24`)/2

# Save mean diversity values during young and old age
write.csv(t(colMeans(shan_meta_sig[-1])),"Diversity_1.csv",row.names = FALSE)

# Measure significance
p <- t.test(shan_meta_sig$Old,shan_meta_sig$Young, alternative = "greater", paired = TRUE)$p.value

if(p > 0.001){
  if(p > 0.01){
    if(p > 0.05){
      p_annotation <- "ns"
    }else{p_annotation <- paste0("\U2731")}
  }else{p_annotation <- paste0("\U2731","\U2731")}
}else{p_annotation <- paste0("\U2731","\U2731","\U2731")}


# Spaghetti plot with mean overlay
p1 <- ggplot(shan_meta, aes(x = Age_mo, y = Shannon, group = mouse)) +
  geom_line(alpha = 0.1, color = "#a8432c") +                
  geom_point(alpha = 0.1,color = "#a8432c") +               
  stat_summary(fun = mean, geom = "line", 
               aes(group = 1), color = "#a8432c", size = 1.2) +  
  stat_summary(fun.data = mean_cl_boot, geom = "errorbar", 
               aes(group = 1), color = "#a8432c", width = 0.2) +
  labs(x = "Age (Months)", y = "Shannon Diversity") +
  annotate("text",x = 15,y = 5.45,label = p_annotation, size = 4, vjust = 0) +
  theme_minimal() +
  scale_y_continuous(limits = c(1.5,5.58), breaks = c(1.5,2.5,3.5,4.5,5.5),guide = guide_axis(cap = "upper")) +
  scale_x_continuous(breaks = c(6,12,18,24),guide = guide_axis(cap = "upper")) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 14,margin = margin(t = 13)),
        axis.title.y = element_text(size = 14,margin = margin(r = 15)),
        # Bold tick labels
        axis.ticks = element_line(color = "black"),
        axis.text.x  = element_text(size = 14),
        axis.text.y  = element_text(size = 14),
        axis.line.x.bottom = element_line(color = "black"),
        axis.line.y.left = element_line(color = "black"),
        # Transparency
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"))


print(p1)
ggsave("Fig_1A.svg", plot = p1,bg = "transparent",width = 4.4, height = 4)

##
##
## Individual level trends in Shannon diversity
##
##

mouse.s <- unique(meta.s$mouse)
shan.s <- data.frame(mouse = mouse.s, Coeff = NA, Const = NA, p = NA, Logp = NA, Significant = NA)

for (m in mouse.s) {
  shan_meta.m <- shan_meta[shan_meta$mouse %in% m,]
  lm.m <- lm(Shannon ~ Age_mo,shan_meta.m)
  coeff.m <- as.numeric(lm.m$coefficients["Age_mo"])
  const.m <- as.numeric(lm.m$coefficients["(Intercept)"])
  t.m <- summary(lm.m)$coefficients["Age_mo", "t value"]
  df.m <- df.residual(lm.m)
  
  # One-tailed p-value: coefficient is greater than zero
  p.m <- pt(t.m, df = df.m, lower.tail = FALSE)
  
  shan.s[shan.s$mouse %in% m,"Coeff"] <- coeff.m
  shan.s[shan.s$mouse %in% m,"Const"] <- const.m
  shan.s[shan.s$mouse %in% m,"p"] <- p.m
  shan.s[shan.s$mouse %in% m,"Logp"] <- log10(p.m)
  shan.s[shan.s$mouse %in% m,"Significant"] <- ifelse(p.m < 0.05,"Yes","No")
}

##
## Plotting results (Figure 1D)
##

# Export Raw data
write.csv(shan.s, "Fig1D_Individualtrends.csv")
#shan.s <- read.csv("Fig1D_Individualtrends.csv", header = TRUE, row.names = 1, check.names = FALSE)

# Regression Coefficients 
p2 <- ggplot(shan.s, aes(x = Coeff, y = -Logp)) +
  geom_vline(xintercept = 0, color = "black", alpha = 0.3, linetype = "dashed") + 
  geom_point(alpha = 1, aes(color = Significant)) + 
  scale_color_manual(values = c("Yes" = "#a8432c", "No" = "black")) +
  labs(x = "Regression Coefficient", y = expression(-log[10](p))) +
  theme_bw() +
  scale_y_continuous(limits = c(0,2.5), expand = c(0,0)) +
  #scale_x_continuous(breaks = c(6,12,18,24)) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 14,margin = margin(t = 13)),
        axis.title.y = element_text(size = 14,margin = margin(r = 15)),
        # Bold tick labels
        axis.text.x  = element_text(size = 14),
        axis.text.y  = element_text(size = 14),
        axis.line.x.bottom = element_line(color = "black"),
        axis.line.y.left = element_line(color = "black"),
        # Thick box around the plot
        panel.border = element_rect(color = "black", fill = NA, size = 1),
        # Transparency
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.position =  "none",
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"))

print(p2)
ggsave("Fig_1D.svg", plot = p2, width = 4.4, height = 4)

##
## Plotting results (Extended Figure 2)
##

# labels 
shan.s <- shan.s %>% mutate(label = paste0(sprintf("y = %.2f % +.2f x", Const, Coeff),"   p",ifelse(p < 0.001, "< 0.001",paste0(" = ", sprintf("%.3f", p)))))

p3 <- ggplot(shan_meta, aes(Age_mo, Shannon)) +
  geom_point(alpha=0.8, color = "#a8432c")+
  geom_smooth(method = "lm", se = TRUE, color = '#6f3d2e', fill = "#8b4c39", size = 0.6, alpha = 0.15)+
  geom_text(
    data = shan.s,
    aes(x = 15, y = 1.65, label = label),
    inherit.aes = FALSE,
    size = 4,
    hjust = 0.5,
    vjust = 0
  ) +
  facet_wrap(~ mouse, nrow = 5, ncol = 4)+
  labs(x = "Age (months)", y = "Shannon Diversity") +
  theme_bw() +
  scale_y_continuous(limits = c(1.5,5), expand = c(0,0)) +
  scale_x_continuous(breaks = c(6,12,18,24)) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 14,margin = margin(t = 13)),
        axis.title.y = element_text(size = 14,margin = margin(r = 13)),
        # Bold tick labels
        axis.text.x  = element_text(size = 14),
        axis.text.y  = element_text(size = 14),
        # Thick box around the plot
        panel.border = element_rect(color = "black", fill = NA, size = 1),
        strip.background = element_rect(fill = "grey20", color = "grey20"),
        strip.text = element_text(color = "white", size = 11),
        # Transparency
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"))

p3
ggsave("EFig_2.svg", plot = p3, width = 10, height = 11, bg = 'transparent')  

##
##
##  Selection Calculations (iCAMP)
##
##

# Filtering samples of mice sampled till 24 Mo (1 - 15 mouseIDs) 
# Filtering time points from middle age to old age (6 Mo - 24 Mo) that have all 15 mice [-43] 
timepoints = c(27,30,34,38,47,52,56,60,64,69,73,77,82,86,91,95,99,104)
mice = c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15)
meta <- meta_raw[meta_raw$Age_wk %in% timepoints & meta_raw$mouse %in% mice, ]
comm <- comm_raw[,row.names(meta)]

# Rarefy the samples to 1500 reads. This normalization removes bias from different sequencing depths
comm_rarefied <- rrarefy(t(as.matrix(comm)),1500)
comm <- comm_rarefied

# Remove all features (columns in comm) which are zero across all samples 
samples <- rownames(meta)
comm <- comm[samples, ,drop = FALSE]
comm <- comm[,colMeans(comm) != 0]

# Prune tree to remove features not present in comm.i
features <- colnames(comm)
tree <- drop.tip(tree_raw, setdiff(tree_raw$tip.label, features)) # dropping features not found in comm.i
shared_taxa <- intersect(colnames(comm), tree$tip.label) # Shared taxa
tree <- ape::keep.tip(tree, shared_taxa)

# Reordering the comm matrix to match tree tip order
tree_tip_order <- tree$tip.label
comm <- comm[, tree_tip_order, drop=FALSE]
stopifnot(identical(colnames(comm), tree$tip.label)) # Verification

# Create explicit meta.group using filtered metadata
meta_group <- data.frame(
  Group = rep("Normal", nrow(meta)),
  row.names = rownames(meta)
)

# We want to group the samples based on Age (in weeks)
group <- as.matrix(meta["Age_wk"])

#################

# Running iCAMP on the data. It takes n = 5000 for generating the null distributions
# The meta.group parameter is used to define which meta community the sample belongs.
# No major intervention, we can consider that the species pool (ideally) that is available 
# to colonize the gut is same for all samples across all age groups is same

set.seed(123)
unlink("new_temp_directory/*", recursive = TRUE)
icamp_results <- icamp.cm(comm = comm, tree = tree, meta.group = meta_group, rand = 5000, pd.wd = "new_temp_directory/")                   

# Summarize bin wise results using icamp.bin
detail = icamp_results$detail

# Save and import icamp output (detail object)
saveRDS(detail, file = "detail.rds")
#detail <- readRDS("detail.rds")

# Filter the taxonomy table to only include the features that are there in the filtered samples
tax <- tax_raw[tax_raw$Feature.ID %in% colnames(comm),]
tax <- parse_taxonomy(tax) # parse taxonomy
tax <- tax[colnames(comm),] # sorting

# run icamp.bins()
icampbin <- icamp.bins(icamp.detail = detail, treat = group, clas = tax, boot = TRUE, rand.time = 1000)

# Saving and exporting results
icamp_results <- createWorkbook()

#save each element of icampbin as a separate sheet in icamp_results
for (name in names(icampbin)){
  addWorksheet(icamp_results,name)
  writeData(icamp_results,name,icampbin[[name]])
}

saveWorkbook(icamp_results,file = "icamp_results.xlsx",overwrite = TRUE)

##Extract icampbin from the saved file
#saved_results_icamp <- "icamp_results.xlsx"
#sheet_names <- getSheetNames(saved_results_icamp)
#icampbin <- lapply(sheet_names,function(sheet){read.xlsx(saved_results_icamp,sheet = sheet)})
#names(icampbin) <- sheet_names

# Determining Bootstrap estimates of Pt for all processes
pairwise_data <- icampbin$Ptuv
within_group_pairwise_data <- pairwise_data[group[pairwise_data$samp1, "Age_wk"] == group[pairwise_data$samp2, "Age_wk"], ] # Keep only within group comparisons

# Add Columns for Deterministic and Stochastic Processes
within_group_pairwise_data$Det <- within_group_pairwise_data$HoS + within_group_pairwise_data$HeS
within_group_pairwise_data$Sto <- 1 - within_group_pairwise_data$Det

# Add column with age groups
within_group_pairwise_data <- merge(within_group_pairwise_data, group, by.x = "samp1", by.y = "row.names",all.x = TRUE) 

# Start bootstrapping #
boot_num <- 30 #bootstrap number
timepoints = c(27,30,34,38,47,52,56,60,64,69,73,77,82,86,91,95,99,104)

# Create environments to store average Pt value across all pairwise comparisons in the bootstrap
Pt_boot <- new.env()
Pt_boot$HoS <- as.data.frame(matrix(NA, nrow = length(timepoints), ncol = boot_num, dimnames = list(unique(timepoints), seq(1,boot_num))))
Pt_boot$HeS <- as.data.frame(matrix(NA, nrow = length(timepoints), ncol = boot_num, dimnames = list(unique(timepoints), seq(1,boot_num))))
Pt_boot$HD <- as.data.frame(matrix(NA, nrow = length(timepoints), ncol = boot_num, dimnames = list(unique(timepoints), seq(1,boot_num))))
Pt_boot$DR <- as.data.frame(matrix(NA, nrow = length(timepoints), ncol = boot_num, dimnames = list(unique(timepoints), seq(1,boot_num))))
Pt_boot$DL <- as.data.frame(matrix(NA, nrow = length(timepoints), ncol = boot_num, dimnames = list(unique(timepoints), seq(1,boot_num))))
Pt_boot$Det <- as.data.frame(matrix(NA, nrow = length(timepoints), ncol = boot_num, dimnames = list(unique(timepoints), seq(1,boot_num))))
Pt_boot$Sto <- as.data.frame(matrix(NA, nrow = length(timepoints), ncol = boot_num, dimnames = list(unique(timepoints), seq(1,boot_num))))

for (process in names(Pt_boot)) {
  
  for (age in timepoints) {
    
    pairwise.age <- within_group_pairwise_data[within_group_pairwise_data$Age_wk %in% age,]
    
    for (boot in 1:boot_num) {
      pop <- pairwise.age[,process]
      sample <- sample(pop, length(pop), replace = TRUE)
      Pt_boot[[process]][row.names(Pt_boot[[process]]) %in% age,boot] <- mean(sample)
      Pt_boot[[process]]$Age <- as.numeric(rownames(Pt_boot[[process]]))
      Pt_boot[[process]]$Process <- rep(process,length(rownames(Pt_boot[[process]])))
    }
  } 
}


##
##  Plotting Results (Extended Figure 4A) 
##

# Export Raw data
Pt_boot_data <- createWorkbook()

#save each element of icampbin as a separate sheet in icamp_results
for (name in names(Pt_boot)){
  addWorksheet(Pt_boot_data,name)
  writeData(Pt_boot_data,name,Pt_boot[[name]])
}
saveWorkbook(Pt_boot_data,file = "EFig4A_Pt_Estimates.xlsx",overwrite = TRUE)

##Extract Pt_boot from the saved file
#saved_results_boot <- "EFig4A_Pt_Estimates.xlsx"
#sheet_names <- getSheetNames(saved_results_boot)
#Pt_boot <- lapply(sheet_names,function(sheet){read.xlsx(saved_results_boot,sheet = sheet)})
#names(Pt_boot) <- sheet_names

# Creating one data frame
Pt_boot_long <- rbind(Pt_boot$HoS,Pt_boot$HeS,Pt_boot$HD,Pt_boot$DR,Pt_boot$DL)
rownames(Pt_boot_long) <- NULL

Pt_boot_long <- pivot_longer(data = Pt_boot_long, cols = -c(Age,Process), values_to = "Pt_value", names_to = "Boot")
Pt_boot_long$Age <- Pt_boot_long$Age * 12/52
Pt_boot_long$Process <- factor(Pt_boot_long$Process, levels = c("HoS", "HeS","HD","DR","DL"))

p4 <- ggplot(data = Pt_boot_long, aes(x = Age, y = Pt_value))+
  geom_point(alpha = 0.1, color = "#a8432c") +
  geom_smooth(method = "loess", se = TRUE, color = 'black', fill = "gray", size = 0.5)+
  stat_summary(fun = mean, geom = "point", color = "black", size = 1.2) +
  labs(x = "Age (Months)", y = "Relative Importance") +
  facet_wrap(~ Process, nrow = 1, ncol = 5)+
  theme_bw() +
  scale_y_continuous(limits = c(0,1), expand = c(0,0),guide = guide_axis(cap = "both")) +
  scale_x_continuous(breaks = c(6,12,18,24),guide = guide_axis(cap = "both")) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 14,margin = margin(t = 13)),
        axis.title.y = element_text(size = 14,margin = margin(r = 13)),
        # Bold tick labels
        axis.text.x  = element_text(size = 14),
        axis.text.y  = element_text(size = 14),
        # Thick box around the plot
        panel.border = element_rect(color = "black", fill = NA, size = 1),
        strip.background = element_rect(fill = "grey20", color = "grey20"),
        strip.text = element_text(color = "white", size = 11),
        # Transparency
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"))

p4
ggsave("EFig_4A.svg", plot = p4, width = 10.5, height = 2.7, bg = "transparent")

#
# Community trajectories analyzed using Aitchison distances. 
# Estimating divergence with age
#

comm_beta <- comm[rownames(meta[round(meta$Age_mo) %in% c(6,12,18,24),]),]
meta_beta <- meta[meta$SampleID %in% rownames(comm_beta),]

# Impute zeros / left-censored values
counts_imputed <- zCompositions::cmultRepl(comm_beta,method = "GBM",output = "p-counts")

# CLR transform (take logarithm and subtract mean log(taxon count) for the same)
log_counts <- log(counts_imputed)
clr_counts <- sweep(log_counts,1,rowMeans(log_counts),"-")

# Aitchison distance = Euclidean distance between CLR profiles
aitchison_dist <- vegdist(clr_counts, method = "euclidean") %>% as.matrix()

# Check Dispersion
set.seed(123)

previous_divergence_df <- meta_beta %>%
  group_by(mouse) %>%
  arrange(Age_mo, .by_group = TRUE) %>%
  mutate(previous_sample = lag(SampleID),previous_age = lag(Age_mo)) %>%
  ungroup() %>%
  filter(!is.na(previous_sample)) %>%
  rowwise() %>%
  mutate(divergence_previous = as.numeric(aitchison_dist[SampleID,previous_sample])) %>%
  ungroup() %>%
  mutate(
    interval = paste0(previous_age, "_to_", Age_mo),
    interval = factor(interval,levels = c("6_to_12","12_to_18","18_to_24")),
    Age_mo = as.numeric(Age_mo),
    mouse = factor(mouse))

# Saving results
write.csv(previous_divergence_df,"Divergence_1.csv")

Divergence_1 <- read.csv("Divergence_1.csv", header = TRUE) %>% select(c("previous_age","divergence_previous")) %>% set_names(c("Age","Divergence")) %>% mutate(Age = factor(round(Age),levels = c(6,12,18)))
comparisons = list(c("6","12"),c("12","18"),c("6","18"))
comp_p = data.frame(comp = 1:length(comparisons), p = NA, annotation = NA, groups = NA)

for (c in comparisons) {
  
  comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"groups"] <- paste0(c[1],"_",c[2])
  
  # Subset points
  group_1 <- Divergence_1[Divergence_1$Age %in% c[1],"Divergence"]
  group_2 <- Divergence_1[Divergence_1$Age %in% c[2],"Divergence"]
  
  # P value
  p <- t.test(group_1,group_2, paired = TRUE, alternative = "less")$p.value
  comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"p"] <- p
  
  if(p > 0.001){
    if(p > 0.01){
      if(p > 0.05){
        comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- "ns"
      }else{comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- paste0("\U2731")}
    }else{comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- paste0("\U2731","\U2731")}
  }else{comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- paste0("\U2731","\U2731","\U2731")}
}


p <- ggplot(Divergence_1,aes(x = Age,y = Divergence)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.65, linewidth = 0.5, fill = "transparent", position = position_dodge(width = 0.5), width = 0.4) +
  geom_point(position = position_dodge(width = 0.5),size = 1.5,alpha = 0.75) +
  annotate("text", x = 1.5, y = 27.5, label = comp_p$annotation[1], size = 3)+
  annotate("text", x = 2.5, y = 27.5, label = comp_p$annotation[2], size = 3)+
  annotate("text", x = 2, y = 29, label = comp_p$annotation[3], size = 3,color = "#A85441")+
  theme_bw() +
  labs(
    x = "Interval (Months)",
    y = "Temporal Variability"
  )+
  scale_y_continuous(lim = c(10,30),guide = guide_axis(cap = "both"), breaks = c(10,15,20,25,30)) +
  scale_x_discrete(expand = expansion(mult = c(0.25, 0.25)), label = c("6 to 12", "12 to 18", "18 to 24")) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 14,margin = margin(t = 13)),
        axis.title.y = element_text(size = 14,margin = margin(r = 15)),
        # Bold tick labels
        axis.ticks.x = element_blank(),
        axis.text.x  = element_text(size = 14),
        axis.text.y  = element_text(size = 14),
        axis.line.x.bottom = element_blank(),
        axis.line.y.left = element_line(color = "black"),
        # Thick box around the plot
        panel.border = element_blank(),
        # No legend
        legend.position = "none",
        # Transparency
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"))

p
ggsave("Fig_1J.svg", plot = p, width = 4.4, height = 3)


##
##  Plotting Results (Figure 1G) 
##


# Summarizing Bootstrap Results for the plot 
Pt_det <- Pt_boot$Det
timepoints_det <- c(27,52,77, 104) # 26 and 78 week readings are not there. Taking closest to 6 Mo and 18 Mo respectively
Pt_det <- Pt_det[Pt_det$Age %in% timepoints_det,]
Pt_det_long <- pivot_longer(Pt_det, cols = -c(Age,Process),names_to = "Boot", values_to = "Pt_value")
Pt_det_long$Age_mo <- factor(round(Pt_det_long$Age * 12/52), levels = c(6,12,18,24))

# Summarize for bar plot
summary_Pt_det_long <- Pt_det_long %>%
  group_by(Age_mo) %>%
  summarise(
    mean = mean(Pt_value),
    ci.low = quantile(Pt_value,0.025),
    ci.up = quantile(Pt_value,0.975),
    .groups = "drop" 
  )

# Save mean selection values
write.csv(summary_Pt_det_long, "Selection_Strength_1.csv")

# Significance measuring using permutation test
# p < 0.05 : *
# p < 0.01 : **
# p < 0.001 : ***

# Statistical significance 

# Collating Pairwise data of Deterministic Selection for 4 time points 
pairwise_data_age <- select(within_group_pairwise_data, c("Det","Age_wk"))
pairwise_data_age$Age_mo <- factor(round(pairwise_data_age$Age_wk * 12/52), levels = c(6,12,18,24))

comparisons = list(c("12","18"),c("12","24"),c("6","18"),c("6","24"))
comp_p = data.frame(comp = 1:length(comparisons), p = NA, annotation = NA)

for (c in comparisons) {
  boot_num <- 10000
  
  # Subset only the two timepoints
  subset_pairwise <- pairwise_data_age[pairwise_data_age$Age_mo %in% c,]
  
  # True difference in selection
  sel1_true <- mean(as.numeric(subset_pairwise[subset_pairwise$Age_mo %in% c[1],]$Det))
  sel2_true <- mean(as.numeric(subset_pairwise[subset_pairwise$Age_mo %in% c[2],]$Det))
  sel_true <- sel1_true - sel2_true
  
  # Create dataframe to save average Det value across all pairwise comparisons in the bootstrap
  selection_boot_dif <- as.data.frame(matrix(NA, nrow = 1, ncol = boot_num))
  colnames(selection_boot_dif) <- seq(1,boot_num)
  
  for (boot in 1:boot_num) {
    shuffled_data <- subset_pairwise
    shuffled_data$Age_mo <- sample(shuffled_data$Age_mo,length(shuffled_data$Age_mo),replace = FALSE)
    sel1 <- mean(as.numeric(shuffled_data[shuffled_data$Age_mo %in% c[1],]$Det))
    sel2 <- mean(as.numeric(shuffled_data[shuffled_data$Age_mo %in% c[2],]$Det))
    sel <- sel1 - sel2
    selection_boot_dif[1,boot] <- sel
  } 
  
  p_two <- (sum(abs(sel_true) <= abs(as.numeric(selection_boot_dif))) + 1)/boot_num
  comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"p"] <- p_two
  
  if(p_two > 0.001){
    if(p_two > 0.01){
      if(p_two > 0.05){
        comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- "ns"
      }else{comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- paste0("\U2731")}
    }else{comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- paste0("\U2731","\U2731")}
  }else{comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- paste0("\U2731","\U2731","\U2731")}
}

# Summarize for bar plot
summary_Pt_det_long <- Pt_det_long %>%
  group_by(Age_mo) %>%
  summarise(
    mean = mean(Pt_value),
    ci.low = quantile(Pt_value,0.025),
    ci.up = quantile(Pt_value,0.975),
    .groups = "drop" 
  )


p5 <- ggplot(summary_Pt_det_long, aes(x = Age_mo, y = mean)) +
  geom_bar(stat = "identity", fill = "#a8432c", alpha = 0.8, width = 0.6, color = "black") +
  # CI intervals (2.5 and 97.5 percentiles)
  geom_errorbar(aes(x = Age_mo, ymin = ci.low, ymax = ci.up),
                width = 0.2, color = "black", size = 0.5, alpha = 0.7,
                inherit.aes = FALSE) +
  labs(x = "Age (Months)", y = "Relative Importance")+
  theme_minimal() +
  scale_y_continuous(limits = c(0,1), expand = c(0,0)) +
  geom_signif(comparisons = comparisons,
    annotations = comp_p$annotation,
    y_position = c(0.75, 0.81, 0.87, 0.93),
    vjust = -0.15,
    tip_length = 0,
    textsize = 3,
    size = 0.6
  )+
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 14,margin = margin(t = 13)),
        axis.title.y = element_text(size = 14,margin = margin(r = 13)),
        # Bold tick labels
        axis.ticks = element_line(color = "black"),
        axis.text.x  = element_text(size = 14),
        axis.text.y  = element_text(size = 14),
        axis.line.x.bottom = element_line(color = "black"),
        axis.line.y.left = element_line(color = "black"),
        # Transparency
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"))

print(p5)
ggsave("Fig_1G.svg",plot = p5, bg = "transparent", width = 4.4, height = 4)  


##
##
##  Binwise Analysis
##
##

# Find Regression Coefficient and p value for the Model Selection ~ Age for all bins

BPtk_raw <- icampbin[["BPtk"]]
BPtk_Det <- BPtk_raw[BPtk_raw$Process %in% c("HeS","HoS"),] %>% select(-Method,-GroupBasedOn, -Process)
BPtk_Det[] <- lapply(BPtk_Det, function(x) as.numeric(as.character(x))) 
BPtk_Det <- aggregate(. ~ Group, data = BPtk_Det, FUN = sum)
BPtk_Det$Age_mo <- BPtk_Det$Group * 12/52

bins <- grep("^bin",colnames(BPtk_Det),value = TRUE)
BPtk_summary <- data.frame(Bin = bins,
                           Baseline = NA,
                           Coeff = NA,
                           p = NA,
                           Age12 = NA)
  
for (b in bins) {
  subset <- data.frame(BPtk_Det[,c(b,"Age_mo")])
  colnames(subset) <- c("Selection","Age")
  subset$Selection <- ifelse(subset$Selection == 0, 0.0001,
                  ifelse(subset$Selection == 1, 0.9999, subset$Selection))
  subset$Selection_Logit <- log(subset$Selection/(1 - subset$Selection))
  model <- lm(Selection_Logit ~ Age, data = subset)
  print(summary(model))
  BPtk_summary[BPtk_summary$Bin %in% b,"Baseline"] <- exp(as.numeric(model$coefficients["(Intercept)"]))/(1 + exp(as.numeric(model$coefficients["(Intercept)"])))
  BPtk_summary[BPtk_summary$Bin %in% b,"Coeff"] <- as.numeric(model$coefficients["Age"])
  BPtk_summary[BPtk_summary$Bin %in% b, "p"] <- summary(model)$coefficients["Age", "Pr(>|t|)"]
  BPtk_summary[BPtk_summary$Bin %in% b,"Age12"] <- subset[subset$Age %in% c(12),"Selection"]
}

# Place holder p = 1 for NAN values
BPtk_summary$p[is.na(BPtk_summary$p)] <- 1
BPtk_summary$Bin <- tools::toTitleCase(BPtk_summary$Bin)

# Assign dominant phylum to each bin from (icamp_results[Bin.TopClass])
BPtk_summary <- left_join(BPtk_summary,icampbin$Bin.TopClass %>% select(Bin,Phylum.maxNamed,Phylum.maxNamed.Percent),by = "Bin")
BPtk_summary <- BPtk_summary %>% mutate(Phylum.maxNamed = case_when(
  Phylum.maxNamed == "Firmicutes" ~ "Bacillota",
  Phylum.maxNamed == "Bacteroidota" ~ "Bacteroidota",
  Phylum.maxNamed == "Actinobacteriota" ~ "Actinobacteriota",
  Phylum.maxNamed == "Cyanobacteria" ~ "Cyanobacteriota",
  Phylum.maxNamed == "Desulfobacterota" ~ "Desulfobacterota",
  Phylum.maxNamed == "Proteobacteria" ~ "Pseudomonadota",
  Phylum.maxNamed == "Patescibacteria" ~ "Actinobacteriota",
  Phylum.maxNamed == "Deferribacterota" ~ "Deferribacterota",
  Phylum.maxNamed == "Verrucomicrobiota" ~ "Verrucomicrobiota"
))

BPtk_summary$Bin <- factor(BPtk_summary$Bin, levels = sort_by.data.frame(BPtk_summary,-BPtk_summary$Baseline)$Bin)
BPtk_summary$BinNo <- sub("^Bin", "", BPtk_summary$Bin)
levels(BPtk_summary$BinNo) <- sub("^Bin","",levels(BPtk_summary$Bin))

##
##  Plotting Results (Figure 2A) 
##

# Export Raw data
write.csv(BPtk_summary, "Fig2A_BinwiseRegression.csv")
#BPtk_summary <- read.csv("Fig2A_BinwiseRegression.csv", header = TRUE, row.names = 1, check.names = FALSE)

p6 <- ggplot(data = BPtk_summary,aes(x = Coeff, y = Baseline)) +
  geom_point(size = 8,
             alpha = 0.5,
             aes(color = as.factor(Phylum.maxNamed)),
             stroke = 0)+
  geom_vline(xintercept = 0, color = "black", alpha = 0.3, linetype = "dashed") +
  labs(x = "Regression Coefficient", y = "Baseline Selection")+
  theme_bw() +
  scale_color_manual(values = c("Bacteroidota" = "#c95151", "Bacillota" = "#7e749a","Pseudomonadota" = "#85a8ce","Actinobacteriota" = "#ceab85"), name = "Dominant Phylum") +
  #scale_y_continuous(limits = c(0,5), expand = c(0,0)) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 14,margin = margin(t = 13)),
        axis.title.y = element_text(size = 14,margin = margin(r = 15)),
        # Bold tick labels
        axis.text.x  = element_text(size = 14),
        axis.text.y  = element_text(size = 14),
        axis.line.x.bottom = element_line(color = "black"),
        axis.line.y.left = element_line(color = "black"),
        # Thick box around the plot
        panel.border = element_rect(color = "black", fill = NA, size = 1),
        # Transparency
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"))

print(p6)
ggsave("Fig_2A.svg", plot = p6, width = 6, height = 4)


#
# Exporting Results for iTOL
#

# Map Feature information to Bin Metadata
asv_bin <- detail$taxabin$sp.bin %>% select("bin.id.new") %>% rownames_to_column(var = "Features")
colnames(asv_bin) <- c("Features","Bin")
BPtk_summary$Bin <- as.numeric(sub("Bin","",BPtk_summary$Bin))
asv_tree_meta <- left_join(asv_bin,BPtk_summary,by = "Bin")
asv_tree <- detail$taxabin$tree

# Add Phylum and lowest taxon annotation to the metadata (asv_tree_meta)
# Filter the taxonomy table to only include the features that are present in asv_meta
tax <- tax_raw[tax_raw$Feature.ID %in% asv_tree_meta$Features,]
rownames(tax) <- tax$Feature.ID
tax_parsed <- parse_taxonomy(tax)

#Sorting
tax <- tax[asv_tree_meta$Features,]
tax_parsed <- tax_parsed[asv_tree_meta$Features,]

tax_parsed %>%
  mutate(
    Species = if_else(
      Species == "uncultured_Erysipelotrichia",
      "Erysipelotrichia",
      Species
    ),
    Genus = if_else(
      Genus == "[Eubacterium]_nodatum_group",
      "Eubacterium",
      Genus
    )
  )

# Function to extract genus if present, else deepest known taxon
extract_taxon <- function(row) {
  
  # Remove species
  row <- row[-length(row)]
  
  # remove NA / empty
  values <- row[!is.na(row) & row != ""]
  
  # filter out unwanted words
  keep <- !grepl("Family|uncultured|unclassified|Incertae_Sedis|sensu_stricto|UCG|A2|RF39|group|GCA-900066575|group|unidentified|gut_metagenome|human_gut|ASF356|metagenome|UBA1819|mouse_gut|gut|mouse",values, ignore.case = TRUE)
  values <- values[keep]
  
  # return deepest remaining taxon
  taxon <- tail(values, 1)
  
  #Post processing
  taxon <- gsub("_", " ", taxon)
  taxon <- gsub("\\[|\\]", "", taxon)
  taxon
  
}

# Add genus and phylum information to asv_tree_meta.
asv_tree_meta$Tax <- tax$Taxon
asv_tree_meta$Phylum <- tax_parsed$Phylum
asv_tree_meta$Taxon <- apply(tax_parsed, 1, extract_taxon)
asv_tree_meta$Family <- tax_parsed$Family


# Export for iTOL
write.tree(asv_tree, file = "iTOL_tree_1.nwk")
write.csv(asv_tree_meta, "iTOL_meta_1.csv", row.names = TRUE)

#
#
# ASVs belonging to the Bacteroidetes Phylum (Bin3). Identifying Subpopulations (F1 and F2)
# F1: Psel
# F2: Psup
#
#

#asv_tree_meta <- read.csv("iTOL_meta_1.csv", header = TRUE, row.names = 1, check.names = FALSE)
asv.bac <- asv_tree_meta[asv_tree_meta$Bin %in% c(3),]$Features
comm.bac <- as.data.frame(comm[,colnames(comm) %in% asv.bac])
comm.bac$Age_mo <- NA


for (sample in rownames(comm.bac)) {
  comm.bac[sample,"Age_mo"] <- meta_raw[sample,"Age_mo"]
}

comm.bac.summary <- comm.bac %>% group_by(Age_mo) %>% summarise(across(where(is.numeric), mean)) %>% column_to_rownames(var = "Age_mo") %>% t() %>% as.data.frame() %>% rownames_to_column(var = "Features")
comm.bac.genus.grouped <- left_join(comm.bac.summary,select(asv_tree_meta,c("Features","Taxon")),by = "Features") %>% group_by(Taxon) %>% summarise(across(where(is.numeric),sum))

# Selection in bin3
sel.bac.summary <- select(BPtk_Det,c(Age_mo, bin3)) 

# Find F1 (Enriched in young and decrease with decreased selection pressure (and hence age)) and F2 (Suppressed and Increase with decreased selection pressure (and hence age)) fractions
asv.bac.selected <- data.frame(Taxon = comm.bac.genus.grouped$Taxon,
                               Coeff = NA,
                               p = NA,
                               Group = NA)

for (f in asv.bac.selected$Taxon) {
  comm.f <- as.numeric(comm.bac.genus.grouped[comm.bac.genus.grouped$Taxon %in% f,][-1]) %>% as.numeric()
  sel.f <- as.numeric(sel.bac.summary$bin3)
  
  cor.result <- cor.test(comm.f, sel.f, method = "pearson")
  asv.bac.selected[asv.bac.selected$Taxon %in% f,"Coeff"] <- as.numeric(cor.result$estimate)
  asv.bac.selected[asv.bac.selected$Taxon %in% f,"p"] <- as.numeric(cor.result$p.value)
  
  if(as.numeric(cor.result$estimate) > 0){
    asv.bac.selected[asv.bac.selected$Taxon %in% f,"Group"] <- "F1"
  }else{asv.bac.selected[asv.bac.selected$Taxon %in% f,"Group"] <- "F2"}
}

asv.bac.selected.comm <- left_join(comm.bac.genus.grouped[order(-comm.bac.genus.grouped$`6.23076923076923`),], asv.bac.selected,by = "Taxon")
asv.bac.selected.comm$FoldChange <- asv.bac.selected.comm$`24`/(asv.bac.selected.comm$`6.23076923076923` + 1)
asv.bac.selected.comm$Log2FC <- log2(asv.bac.selected.comm$FoldChange)

write.csv(asv.bac.selected.comm,file = "SelectedGenera.csv", row.names = TRUE)
#asv.bac.selected.comm <- read.csv("SelectedGenera.csv", header = TRUE, row.names = 1, check.names = FALSE)


##
##  Plotting Results (Extended Figure 6B) 
##

# Total abundance of F1 and F2, correlation with selection strengths and age
asv.bac.selected.comm.summary <- asv.bac.selected.comm %>% select(c("Taxon","6.23076923076923","6.92307692307692","7.84615384615385","8.76923076923077","10.8461538461538","12","12.9230769230769","13.8461538461538","14.7692307692308","15.9230769230769","16.8461538461538","17.7692307692308","18.9230769230769","19.8461538461538","21","21.9230769230769","22.8461538461538","24","Group")) %>% group_by(Group) %>% summarise(across(where(is.numeric),sum)) %>% column_to_rownames("Group")
cor.result.F1 <- cor.test(as.numeric(asv.bac.selected.comm.summary["F1",]),as.numeric(sel.bac.summary$bin3), method = "pearson")
cor.result.F2 <- cor.test(as.numeric(asv.bac.selected.comm.summary["F2",]),as.numeric(sel.bac.summary$bin3), method = "pearson")

# Create dataframe for plotting
Fractions_data <- data.frame(Selection = as.numeric(sel.bac.summary$bin3),
                             Age = as.numeric(colnames(asv.bac.selected.comm.summary)),
                             F1.abund = as.numeric(asv.bac.selected.comm.summary["F1",]),
                             F2.abund = as.numeric(asv.bac.selected.comm.summary["F2",]))

Fractions_data$F1.RA <- Fractions_data$F1.abund/(Fractions_data$F1.abund + Fractions_data$F2.abund)
Fractions_data$F2.RA <- Fractions_data$F2.abund/(Fractions_data$F1.abund + Fractions_data$F2.abund)

# RA vs Selection
p7.1 <- ggplot(data = Fractions_data, aes(x = Selection))+
  geom_smooth(aes(x = Selection, y = F1.RA),color = "black",fill = "grey10", alpha = 0.1) +
  geom_smooth(aes(x = Selection, y = F2.RA),color = "#a8432c", fill = "#a8432c", alpha = 0.1) +
  theme_minimal()+
  scale_x_reverse() +
  theme_bw() +
  labs(x = "Selection Strength", y = "Bin-level Relative Abundance") + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 14,margin = margin(t = 13)),
        axis.title.y = element_text(size = 14,margin = margin(r = 15)),
        # Bold tick labels
        axis.text.x  = element_text(size = 14),
        axis.text.y  = element_text(size = 14),
        axis.line.x.bottom = element_line(color = "black"),
        axis.line.y.left = element_line(color = "black"),
        # Thick box around the plot
        panel.border = element_rect(color = "black", fill = NA, size = 1),
        # Transparency
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"))

# RA vs Age
p7.2 <- ggplot(data = Fractions_data, aes(x = Age))+
  geom_smooth(aes(x = Age, y = F1.RA),color = "black",fill = "grey10", alpha = 0.1) +
  geom_smooth(aes(x = Age, y = F2.RA),color = "#a8432c", fill = "#a8432c", alpha = 0.1) +
  theme_minimal()+
  theme_bw() +
  scale_y_continuous(limits = c(0,1), breaks = c(0,0.5,1)) +
  scale_x_continuous(breaks = c(6,12,18,24)) +
  labs(x = "Age (Months)", y = "Bin-level Relative Abundance") + 
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 11,margin = margin(t = 5)),
        axis.title.y = element_text(size = 11,margin = margin(r = 6)),
        # Bold tick labels
        axis.text.x  = element_text(size = 11),
        axis.text.y  = element_text(size = 11),
        axis.line.x.bottom = element_line(color = "black"),
        axis.line.y.left = element_line(color = "black"),
        # Thick box around the plot
        panel.border = element_rect(color = "black", fill = NA, size = 1),
        # Transparency
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"))

# inset p7.2 in p7.1
library(patchwork)
p7 <- p7.1 + inset_element(p7.2, left = 0.03, bottom = 0.2, right = 0.63, top = 0.8)
p7
ggsave("EFig_6B.svg", plot = p7, width = 4.4, height = 4)

#
# Plotting Results (Extended Figure 6C) 
#

plot_df <- select(asv.bac.selected.comm, c("Taxon","Group","Coeff","p")) %>%
  mutate(
    Taxon = str_replace(Taxon, " sp\\.$", ""),
    Taxon = str_replace(Taxon,"Prevotellaceae UCG-001","Prevotellaceae"),
    Group = factor(Group, levels = c("F1", "F2")),
    Taxon = fct_reorder(Taxon, Coeff),
    p_annotation = case_when(
      p < 0.001 ~ paste0("\U2731","\U2731","\U2731"),
      p < 0.01  ~ paste0("\U2731","\U2731"),
      p < 0.05  ~ paste0("\U2731"),
      TRUE      ~ ""),
    label_hjust = if_else(Coeff > 0, 1.06, -0.06),
    sig_vjust = if_else(Coeff > 0, 1.5, -0.7)
    )

group_colours <- c("F1" = "grey5","F2" = "#A85441")

p8 <- ggplot(plot_df,aes(x = Coeff,y = Taxon,fill = Group)) +
  geom_vline(xintercept = 0,colour = "#A85441",linetype = "dashed",linewidth = 0.65) +
  geom_col(width = 0.68,colour = NA) +
  geom_text(aes(x = 0,label = Taxon,hjust = label_hjust),
    colour = "black",
    fontface = "plain",
    size = 14 / .pt) +
  geom_text(
    aes(x = Coeff,label = p_annotation,vjust = sig_vjust),
    position = position_dodge(width = 0.8),
    hjust = 0.5,
    angle = 90,
    size = 2
  )+
  scale_fill_manual(values = group_colours,name = "Group",labels = c("F1" = expression(P[sel]),"F2" = expression(P[sup]))) +
  scale_x_continuous(
    breaks = c(-1,0,1),
    #expand = expansion(mult = c(0.22, 0.13)),
    limits = c(-1,1),
    guide = guide_axis(cap = "both")) +
  labs(x = "Pearson Correlation Coefficient",y = NULL) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.text.x = element_text(colour = "black",size = 14),
    axis.title.x = element_text(face = "plain",margin = margin(t = 8), size = 14),
    panel.border = element_blank(),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    legend.key = element_blank(),
    plot.margin = margin(t = 8,r = 28,b = 8,l = 28),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "transparent", colour = NA),
    plot.background = element_rect(fill = "transparent", colour = NA),
    legend.background = element_rect(fill = "transparent"),
    legend.box.background = element_rect(fill = "transparent")) +
  coord_cartesian(clip = "off")

p8
ggsave("EFig_6C.svg", plot = p8, width = 5.2, height = 4)

#
# Finding functional trait differences between subpopulations F1 and F2
#

# Export data for PICRUST2
biom_dummy <- data.frame(Feature = asv_tree_meta[asv_tree_meta$Taxon %in% asv.bac.selected$Taxon,]$Features,
                         F1 = as.numeric(asv_tree_meta[asv_tree_meta$Taxon %in% asv.bac.selected$Taxon,]$Taxon %in% asv.bac.selected[asv.bac.selected$Group %in% "F1",]$Taxon),
                         F2 = as.numeric(asv_tree_meta[asv_tree_meta$Taxon %in% asv.bac.selected$Taxon,]$Taxon %in% asv.bac.selected[asv.bac.selected$Group %in% "F2",]$Taxon))

# Numeric Matrix to write to BIOM format
mat <- as.matrix(biom_dummy[,-1])          
storage.mode(mat) <- "numeric"          
rownames(mat) <- as.character(biom_dummy$Feature)
colnames(mat) <- as.character(colnames(mat))

# Export to Biom file
biom_obj <- make_biom(data = mat)
write_biom(biom_obj, "dummy_table.biom")


## Import results from PICRUST2
path_abund <- read.table("path_abun_unstrat.tsv", header = TRUE) %>% as.data.frame() 

# Plotting total number of pathways
# Calculate shared and group-specific pathway counts
p9_data <- tibble::tibble(
  Group = c("F1", "F2"),
  Shared = c(
    sum(!path_abund$F1 == 0 & !path_abund$F2 == 0),
    sum(!path_abund$F1 == 0 & !path_abund$F2 == 0)
  ),
  Unique = c(
    sum(!path_abund$F1 == 0 & path_abund$F2 == 0),
    sum(path_abund$F1 == 0 & !path_abund$F2 == 0)
    )
) %>% mutate(Total = Shared + Unique)

# Plotting stacked bar plot
p9 <- ggplot(p9_data,aes(x = Group, y = Total)) +
  # Shaded section: pathways shared with the other group
  geom_col(aes(y = Shared),fill = "#A33A32",linewidth = 0.9, width = 0.9) +
  geom_col(aes(colour = Group), fill = "white",linewidth = 0.9, width = 0.9, alpha = 0.9) +
  scale_color_manual(values = c("F2" = "#A85441", "F1" = "grey5")) +
  # Total pathway labels
  geom_text(
    aes(y = Total,label = Total,colour = Group),
    vjust = -0.45,
  ) +
  ## Shared pathway labels
  #geom_text(aes(y = Shared,label = Shared),
  #  vjust = 1.4,
  #  colour = "#6e2c1f",
  #) +
  scale_y_continuous(limits = c(0,350), guide = guide_axis(cap = "both")) +
  scale_x_discrete(expand = c(1,0),guide = guide_axis(cap = "both")) +
  labs(x = NULL,y = "Number of Pathways") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 14,margin = margin(t = 8)),
        axis.title.y = element_text(size = 14,margin = margin(r = 8)),
        # Bold tick labels
        axis.text.x  = element_blank(),
        axis.text.y  = element_text(size = 14),
        axis.line.x.bottom = element_blank(),
        axis.line.y.left = element_line(color = "black"),
        axis.ticks.x = element_blank(),
        # Thick box around the plot
        panel.border = element_blank(),
        # No legend
        legend.position = "none",
        # Transparency
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"))

p9
ggsave("Fig_2C1.svg", plot = p9, width = 1.9, height = 3)

#
# Pathways found only in the F2 population
#

# Select Pathways found in F2 only
F2.pathways <- data.frame(PName = path_abund[path_abund$F1 == 0,]$pathway)

#Import mapping file
load("MetaCyc_pathway_map.RData")
path_map <- as.data.frame(MetaCyc_pathway_map) %>% rownames_to_column("PName")
F2.pathways_annot <- left_join(F2.pathways,path_map,by = "PName")

# Save list of pathways
write.csv(F2.pathways,"Pathways_F2_1.csv")
write.csv(F2.pathways_annot,"Pathways_F2_1_annotated.csv")

#
# Validating at the community level (Which pathways are unregulated) 
# Plotting Results (Extended Figure 8) 
#

# Find functional capacity of all microbes in the cohort
# Input data for picrust2, directly exported from qiime2 results on cluster

# Import results from PICRUST2
# Load pathway abundance and F2.pathways
path_abundance_total <- read.delim("path_abun_unstrat_total.tsv", check.names = FALSE)
rownames(path_abundance_total) <- path_abundance_total[,1]
path_abundance_total <- path_abundance_total[,-1]

#Extract pathways found only in F2
F2.pathways <- read.csv("Pathways_F2_1.csv",row.names = 1)$PName
path_abundance_total <- path_abundance_total[rownames(path_abundance_total) %in% F2.pathways,]

#Import mapping file
load("MetaCyc_pathway_map.RData")
path_map <- as.data.frame(MetaCyc_pathway_map) %>% rownames_to_column("PName") %>% select(c("Superclass2","PName"))

# Remove all samples filtered out from metadata
path_abundance_total <- path_abundance_total[,colnames(path_abundance_total) %in% meta$SampleID]

# Mean pathway abundance per age group
path_abund_total_summ <- path_abundance_total %>% t() %>% as.data.frame() %>% rownames_to_column(var = "SampleID") %>% left_join(meta %>% select(c("Age_mo","SampleID")), by = "SampleID") %>%
  ungroup() %>% group_by(Age_mo) %>% summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE))) %>% column_to_rownames(var = "Age_mo")

# Normalize data. Each column (pathway) is normalized by the mean pathway abundance
# Add pseudo count (smallest nonzero number/2 to all entries)
epsilon <- min(path_abund_total_summ[!path_abund_total_summ == 0])/2
path_abund_total_corrected <- as.matrix(path_abund_total_summ + epsilon)
storage.mode(path_abund_total_corrected) <- "numeric"
p10_data <- sweep(path_abund_total_corrected, MARGIN = 2, STATS = path_abund_total_corrected[1,], FUN = "/") %>% t() %>% as.data.frame() %>% rownames_to_column(var = "PName") %>% left_join(path_map, by = "PName")

# In process names, replace '&&' with ' & '
p10_data$Superclass2 <- gsub("&&", " & ", p10_data$Superclass2, fixed = TRUE)

# Select only 4 age groups
p10_data <- p10_data %>% select(c("PName","6.23076923076923","12","17.7692307692308","24","Superclass2"))
colnames(p10_data) <- c("PName","6","12","18","24","Superclass2")

# Subset pathways belonging only to top 5 most abundant processes

selected_processes <- c(
  "Amino Acid Biosynthesis",
  "Carbohydrate Degradation",
  "Cofactor, Carrier, and Vitamin Biosynthesis",
  "Inorganic Nutrient Metabolism",
  "Fermentation"
)

p10_data <- p10_data[p10_data$Superclass2 %in% selected_processes,] %>% as.data.frame()

# Calculating correlation to selection strength
Selection <- icampbin$Pt %>% select(c(Group,HeS,HoS)) 
Selection <- Selection[Selection$Group %in% c(27,52,77,104),]
Selection$Det <- as.numeric(Selection$HeS) + as.numeric(Selection$HoS)

# Add coeff to p10_data
p10_data$Corr <- NA
for (path in p10_data$PName) {
  abundance <- as.numeric(p10_data[p10_data$PName %in% path,c("6","12","18","24")])
  selection <- as.numeric(Selection$Det)
  cor.result <- cor.test(abundance, selection, method = "pearson")
  p10_data[p10_data$PName %in% path,"Corr"] <- as.numeric(cor.result$estimate)
}

#
# Plotting Extended Data Figure 8
# Pathway abundance heatmap + selection correlation heatmap
#

# Mark the column with correlation data
correlation_column <- "Corr"

# Identify age columns
age_columns <- setdiff(colnames(p10_data),c("PName","Superclass2",correlation_column))
age_values <- suppressWarnings(as.numeric(age_columns))
age_order <- order(age_values)

# Order the age columns
age_columns_ordered <- age_columns[age_order]
age_values_ordered <- age_values[age_order]

# Prepare the input table
pathway_table <- p10_data %>% select(PName,all_of(age_columns_ordered),Superclass2,all_of(correlation_column)) %>%
  mutate(
    PName = as.character(PName),
    Superclass2 = as.character(Superclass2),
    Correlation = as.numeric(.data[[correlation_column]])
    )

# Replace missing pathway names
pathway_table$PName[is.na(pathway_table$PName) | pathway_table$PName == ""] <- "Unnamed pathway"

# Replace missing process labels
pathway_table$Superclass2[is.na(pathway_table$Superclass2) | pathway_table$Superclass2 == ""] <- "Unclassified"

# Convert age columns to numeric
pathway_table[age_columns_ordered] <- lapply(pathway_table[age_columns_ordered],function(x) {as.numeric(as.character(x))})

# Build pathway-by-age matrix
abundance_mat <- pathway_table %>% remove_rownames() %>% select(PName,all_of(age_columns_ordered)) %>% column_to_rownames("PName") %>% as.matrix()
storage.mode(abundance_mat) <- "numeric"
colnames(abundance_mat) <- format(age_values_ordered,trim = TRUE,scientific = FALSE)

# Build process and correlation vectors
process_vector <- pathway_table$Superclass2[match(rownames(abundance_mat),pathway_table$PName)]
names(process_vector) <- rownames(abundance_mat)
process_vector[is.na(process_vector) | process_vector == ""] <- "Unclassified"

# Correlation vector
correlation_vector <- pathway_table$Correlation[match(rownames(abundance_mat), pathway_table$PName)]
names(correlation_vector) <- rownames(abundance_mat)

# Ordering the pathways based on magnitude of change with age
# Calculate age-related change (absolute difference between fold change @ 24 Mo and fold change @ 6 Mo [i.e. 1])
youngest_column <- 1
oldest_column <- ncol(abundance_mat)
change_with_age <- abundance_mat[, oldest_column] - abundance_mat[, youngest_column]
names(change_with_age) <- rownames(abundance_mat)

# Order pathways by process and age-related change
process_factor <- factor(process_vector, levels = unique(process_vector))
row_order <- order(process_factor,change_with_age,decreasing = FALSE)
heat_mat <- abundance_mat[row_order, ,drop = FALSE]

# Order process, correlation and change with age vectors
process_factor <- droplevels(process_factor[row_order])
correlation_vector <- correlation_vector[row_order]
change_with_age <- change_with_age[row_order]

# Create pathway heatmap color scale
heat_min <- min(heat_mat,na.rm = TRUE)
heat_max <- max(heat_mat,na.rm = TRUE)
pathway_col_fun <- colorRamp2(c(heat_min,(heat_min + heat_max) / 2, heat_max),c("#F7F1E8","#D6B3A8","#8F4F49"))
pathway_legend_at <- c(heat_min,(heat_min + heat_max) / 2,heat_max)

# Create independent correlation heatmap scale
correlation_mat <- matrix(correlation_vector,ncol = 1,dimnames = list(rownames(heat_mat),"Correlation"))
correlation_min <- min(correlation_mat,na.rm = TRUE)
correlation_max <- max(correlation_mat,na.rm = TRUE)

# Use a divergent palette if both positive & negative values are there. Otherwise single volor gradient
if (correlation_min < 0 && correlation_max > 0) {
  
  correlation_limit <- max(abs(correlation_min), abs(correlation_max))
  correlation_col_fun <- colorRamp2(c(-correlation_limit,0,correlation_limit),c("#52796F","#F4F1DE","#946855"))
  correlation_legend_at <- c(-correlation_limit,0,correlation_limit)
  
} else {
  
  correlation_mid <- (correlation_min + correlation_max) / 2
  correlation_col_fun <- colorRamp2(c(correlation_min,correlation_mid,correlation_max),c("#F7F1E8","#AFC8C1","#52796F"))
  correlation_legend_at <- c(correlation_min,correlation_mid,correlation_max)
}

# Wrap horizontal process labels
process_label_width <- 23
process_labels_wrapped <- str_wrap(as.character(process_factor),width = process_label_width)
process_labels_wrapped <- factor(process_labels_wrapped,levels = unique(process_labels_wrapped))

# Independent correlation heatmap
correlation_ht <- Heatmap(
  correlation_mat,
  name = "Correlation",
  
  # Set color palette
  col = correlation_col_fun,
  na_col = "#FFFFFF",
  
  # Keep rows in exactly the same order
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  # Keep the process block structure aligned
  row_split = process_labels_wrapped,
  row_gap = unit(3,"mm"),
  row_title_gp = gpar(
    fontsize = 7,
    fontface = "bold",
    col = "#4A403B",
    just = "left"
  ),
  
  # Columns title
  column_title = "Cor",
  column_title_side = "bottom",
  column_title_rot = 0,
  column_title_gp = gpar(
    fontsize = 8,
    fontface = "bold",
    col = "#4A403B"
  ),
  
  # Hide pathway names here
  show_row_names = FALSE,
  show_column_names = FALSE,

  # Use thick rounded borders for the correlation heatmap
  rect_gp = gpar(type = "none"), # Turn off standard borders so they don't overlap the rounded shapes
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.roundrect(
      x = x, 
      y = y, 
      width = width - unit(1.5, "mm"),   
      height = height - unit(1.5, "mm"), 
      r = unit(1.5, "mm"),               
      gp = gpar(
        fill = fill,          
        col = "#FFFFFF",      
        lwd = 2.5             
      )
    )
  },
  
  # No black border
  border = FALSE,
  
  # Legend details
  heatmap_legend_param = list(
    title = "Correlation Coeff",
    direction = "horizontal",
    at = correlation_legend_at,
    labels = format(round(correlation_legend_at, 2)),
    title_gp = gpar(fontsize = 8),
    labels_gp = gpar(fontsize = 8),
    legend_height = unit(30,"mm")
  )
)

# Independent pathway heatmap
pathway_ht <- Heatmap(
  heat_mat,
  name = "Fold Change",
  
  # Select Palette
  col = pathway_col_fun,
  na_col = "#FFFFFF",
  
  row_split = process_labels_wrapped,
  cluster_rows = FALSE,
  cluster_row_slices = FALSE,
  cluster_columns = FALSE,
  row_gap = unit(3,"mm"),
  
  # Process names remain on the left
  row_title_side = "left",
  row_title_rot = 0,
  row_title_gp = gpar(
    fontsize = 7,
    fontface = "bold",
    col = "#4A403B",
    just = "left"
  ),
  
  # Pathway names on the right
  show_row_names = TRUE,
  row_names_side = "right",
  row_names_gp = gpar(
    fontsize = 7,
    col = "#333333"
  ),
  row_names_max_width = unit(75,"mm"),
  
  # Adds Age below the age labels
  column_title = "Age",
  column_title_side = "bottom",
  column_title_rot = 0,
  column_title_gp = gpar(
    fontsize = 8,
    fontface = "bold",
    col = "#4A403B"
  ),
  
  # Age labels
  show_column_names = TRUE,
  column_names_gp = gpar(fontsize = 8,col = "#333333"),
  column_names_rot = 0,
  
  # Standard cells
  rect_gp = gpar(
    col = "#FFFFFF",
    lwd = 0.35
  ),
  
  border = TRUE,
  
  # Legend Details
  heatmap_legend_param = list(
    title = "Fold Change",
    direction = "horizontal",
    at = pathway_legend_at,
    labels = format(round(pathway_legend_at, 2)),
    title_gp = gpar(fontsize = 8),
    labels_gp = gpar(fontsize = 8),
    legend_height = unit(30,"mm")
  )
)


# Combine heatmaps
combined_ht <- correlation_ht + pathway_ht

# Display
grid.newpage()
draw(combined_ht,ht_gap = unit(5,"mm"),
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  merge_legends = FALSE)

# Export PDF
pdf("EFig_8.pdf",width = 82 / 25.4,height = 220 / 25.4,useDingbats = FALSE)
draw(combined_ht,ht_gap = unit(5,"mm"),
     heatmap_legend_side = "bottom",
     annotation_legend_side = "bottom",
     merge_legends = FALSE)

dev.off()


# Export SVG
svg("EFig_8.svg",width = 82 / 25.4,height = 220 / 25.4,pointsize = 8,bg = "white")
draw(combined_ht,ht_gap = unit(5,"mm"),
     heatmap_legend_side = "bottom",
     annotation_legend_side = "bottom",
     merge_legends = FALSE)

dev.off()

