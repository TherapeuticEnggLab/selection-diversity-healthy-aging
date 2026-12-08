# Analysis of Male mice (After removing outlier) from a study by Kawamoto et al. Data has been processed using QIIME2. This is for the 7 male mice. All features with abundance less than 20 (across all the 7 mice) 
# and present in less than 2 samples have been removed. All qiime2 files have been prefixed with 'f' to indicate this filtering process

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

# Import required files (community matrix, metadata, phylogenetic tree, taxonomic information)
comm_raw <- read_qza("ftable.qza")$data
tree_raw <- read_qza("frooted-tree.qza")$data
meta_raw <- as.data.frame(read.table("Metadata_Kawamoto.txt", row.names = 1, header = TRUE, sep = '\t'))
tax_raw <- read_qza("ftaxonomy.qza")$data


#Select required columns from metadata
meta_raw <- dplyr::select(meta_raw,c("Age","Mouse"))
colnames(meta_raw) <- c("Age_mo","mouse")
meta_raw$'SampleID' <- row.names(meta_raw)


##
##
##  Shannon Diversity Calculations
##
##


# Filtering samples from middle age to old age (6 Mo - 24 Mo)
timepoints = c(6,12,18,24)
meta.s <- meta_raw[meta_raw$Age_mo %in% timepoints, ]
comm.s <- comm_raw[,row.names(meta.s)]

# Make a phyloseq object with community matrix and metadata
ps.s <- phyloseq(otu_table(as.matrix(comm.s),taxa_are_rows = TRUE), sample_data(meta.s))

# Estimate Shannon diversity
shan <- estimate_richness(ps.s, measures = "Shannon") %>% rownames_to_column("SampleID")
shan_meta <- left_join(shan, meta.s, by = "SampleID")

##
## Plotting results (Figure 1C)
##

# Export Raw data
write.csv(shan_meta, "Fig1C_Shannon.csv")
#shan_meta <- read.csv("Fig1C_Shannon.csv", header = TRUE, row.names = 1, check.names = FALSE)

# Student t test between Young (6+12) Mo and and old (18+24) Mo diversity values
shan_meta_sig <- shan_meta[round(shan_meta$Age_mo) %in% c(6,12,18,24) & shan_meta$mouse < 16,c("Shannon","mouse","Age_mo")] %>% pivot_wider(names_from = Age_mo, values_from = Shannon)
shan_meta_sig$Young <- (shan_meta_sig$`6`+ shan_meta_sig$`12`)/2
shan_meta_sig$Old <- (shan_meta_sig$`18` + shan_meta_sig$`24`)/2

# Save mean diversity values during young and old age
write.csv(t(colMeans(shan_meta_sig[-1])),"Diversity_2M.csv",row.names = FALSE)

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
  annotate("text",x = 15,y = 5.45,label = p_annotation, size = 4, vjust = 0, fontface = "bold") +
  theme_minimal() +
  scale_y_continuous(limits = c(1.5,5.58),breaks = c(1.5,2.5,3.5,4.5,5.5),guide = guide_axis(cap = "upper")) +
  scale_x_continuous(breaks = c(6,12,18,24),guide = guide_axis(cap = "upper")) +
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


print(p1)
ggsave("Fig_1C.svg", plot = p1,bg = "transparent",width = 4.4, height = 4)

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
## Plotting results (Figure 1F)
##

# Export Raw data
write.csv(shan.s, "Fig1F_Individualtrends.csv")
#shan.s <- read.csv("Fig1F_Individualtrends.csv", header = TRUE, row.names = 1, check.names = FALSE)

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
        legend.background = element_rect(fill = "transparent"),
        legend.box.background = element_rect(fill = "transparent"),
        legend.position = "none")

print(p2)
ggsave("Fig_1F.svg", plot = p2, width = 4.4, height = 4)

##
## Plotting results (Extended Figure 4B)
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
  facet_wrap(~ mouse, nrow = 3, ncol = 4)+
  labs(x = "Age (months)", y = "Shannon Diversity") +
  theme_bw() +
  #scale_y_continuous(limits = c(1.5,5), expand = c(0,0)) +
  scale_x_continuous(breaks = c(6,12,18,24),expand = expansion(mult = 0.05)) +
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
ggsave("EFig_4B.svg", plot = p3, width = 10, height = 4.4, bg = 'transparent')  

##
##
##  Selection Calculations (iCAMP)
##
##

# Filtering time points from middle age to old age (6 Mo - 24 Mo) 
timepoints = c(6,12,18,24)
meta <- meta_raw[meta_raw$Age_mo %in% timepoints, ]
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
group <- as.matrix(meta["Age_mo"])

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
within_group_pairwise_data <- pairwise_data[group[pairwise_data$samp1, "Age_mo"] == group[pairwise_data$samp2, "Age_mo"], ] # Keep only within group comparisons

# Add Columns for Deterministic and Stochastic Processes
within_group_pairwise_data$Det <- within_group_pairwise_data$HoS + within_group_pairwise_data$HeS
within_group_pairwise_data$Sto <- 1 - within_group_pairwise_data$Det

# Add column with age groups
within_group_pairwise_data <- merge(within_group_pairwise_data, group, by.x = "samp1", by.y = "row.names",all.x = TRUE) 

# Start bootstrapping #
boot_num <- 30 #bootstrap number
timepoints = c(6,12,18,24)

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
    
    pairwise.age <- within_group_pairwise_data[within_group_pairwise_data$Age_mo %in% age,]
    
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
##  Plotting Results (Extended Figure 5C) 
##

# Export Raw data
Pt_boot_data <- createWorkbook()

#save each element of icampbin as a separate sheet in icamp_results
for (name in names(Pt_boot)){
  addWorksheet(Pt_boot_data,name)
  writeData(Pt_boot_data,name,Pt_boot[[name]])
}
saveWorkbook(Pt_boot_data,file = "EFig5C_Pt_Estimates.xlsx",overwrite = TRUE)

##Extract Pt_boot from the saved file
#saved_results_boot <- "EFig5C_Pt_Estimates.xlsx"
#sheet_names <- getSheetNames(saved_results_boot)
#Pt_boot <- lapply(sheet_names,function(sheet){read.xlsx(saved_results_boot,sheet = sheet)})
#names(Pt_boot) <- sheet_names

# Creating one data frame
Pt_boot_long <- rbind(Pt_boot$HoS,Pt_boot$HeS,Pt_boot$HD,Pt_boot$DR,Pt_boot$DL)
rownames(Pt_boot_long) <- NULL

Pt_boot_long <- pivot_longer(data = Pt_boot_long, cols = -c(Age,Process), values_to = "Pt_value", names_to = "Boot")
Pt_boot_long$Process <- factor(Pt_boot_long$Process, levels = c("HoS", "HeS","HD","DR","DL"))

p4 <- ggplot(data = Pt_boot_long, aes(x = Age, y = Pt_value))+
  geom_point(alpha = 0.1, color = "#a8432c") +
  geom_smooth(method = "loess", se = TRUE, color = 'black', fill = "gray", size = 0.5)+
  stat_summary(fun = mean, geom = "point", color = "black", size = 1.2) +
  labs(x = "Age (Months)", y = "Relative Importance") +
  facet_wrap(~ Process, nrow = 1, ncol = 5)+
  theme_bw() +
  scale_y_continuous(limits = c(0,1), expand = c(0,0)) +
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

print(p4)
ggsave("EFig_5C.svg", plot = p4, width = 10.5, height = 2.7, bg = "transparent")


##
##  Plotting Results (Figure 1I) 
##


# Summarizing Bootstrap Results for the plot 
Pt_det <- Pt_boot$Det
timepoints_det <- c(6,12,18,24) # 26 and 78 week readings are not there. Taking closest to 6 Mo and 18 Mo respectively
Pt_det <- Pt_det[Pt_det$Age %in% timepoints_det,]
Pt_det_long <- pivot_longer(Pt_det, cols = -c(Age,Process),names_to = "Boot", values_to = "Pt_value")
Pt_det_long$Age_mo <- factor(round(Pt_det_long$Age), levels = c(6,12,18,24))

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
write.csv(summary_Pt_det_long, "Selection_Strength_2M.csv")

# Significance measuring using permutation test
# p < 0.05 : *
# p < 0.01 : **
# p < 0.001 : ***

# Statistical significance 

# Collating Pairwise data of Deterministic Selection for 4 time points 
pairwise_data_age <- select(within_group_pairwise_data, c("Det","Age_mo"))
pairwise_data_age$Age_mo <- factor(round(pairwise_data_age$Age_mo), levels = c(6,12,18,24))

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
ggsave("Fig_1I.svg",plot = p5, bg = "transparent", width = 4.4, height = 4)  

#
# Community trajectories analyzed using Aitchison distances. 
# Estimating divergence with age
#

comm_beta <- comm[rownames(meta[meta$Age_mo %in% c(6,12,18,24),]),]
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
write.csv(previous_divergence_df,"Divergence_2M.csv")

Divergence_2M <- read.csv("Divergence_2M.csv", header = TRUE) %>% select(c("previous_age","divergence_previous")) %>% set_names(c("Age","Divergence")) %>% mutate(Age = factor(round(Age),levels = c(6,12,18)))
comparisons = list(c("6","12"),c("12","18"),c("6","18"))
comp_p = data.frame(comp = 1:length(comparisons), p = NA, annotation = NA, groups = NA)

for (c in comparisons) {
  
  comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"groups"] <- paste0(c[1],"_",c[2])
  
  # Subset points
  group_1 <- Divergence_2M[Divergence_2M$Age %in% c[1],"Divergence"]
  group_2 <- Divergence_2M[Divergence_2M$Age %in% c[2],"Divergence"]
  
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


p <- ggplot(Divergence_2M,aes(x = Age,y = Divergence)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.65, linewidth = 0.5, fill = "transparent", position = position_dodge(width = 0.5), width = 0.4) +
  geom_point(position = position_dodge(width = 0.5),size = 1.5,alpha = 0.75) +
  annotate("text", x = 1.5, y = 28.5, label = comp_p$annotation[1], size = 3)+
  annotate("text", x = 2.5, y = 28.5, label = comp_p$annotation[2], size = 3)+
  annotate("text", x = 2, y = 30, label = comp_p$annotation[3], size = 3,color = "#A85441")+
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
ggsave("Fig_1L.svg", plot = p, width = 4.4, height = 3)
