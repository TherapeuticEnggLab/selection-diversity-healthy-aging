# Analysis of Female mice (including outlier) from a study by Kawamoto et al. Data has been processed using QIIME2. This is for the 11 female mice. All features with abundance less than 20 (across all the 11 mice) 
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
## Plotting results (Supplementary Figure 1A)
##

# Export Raw data
write.csv(shan_meta, "SFig1A_Shannon.csv")
#shan_meta <- read.csv("SFig1A_Shannon.csv", header = TRUE, row.names = 1, check.names = FALSE)

# Student t test between Young (6+12) Mo and and old (18+24) Mo diversity values
shan_meta_sig <- shan_meta[round(shan_meta$Age_mo) %in% c(6,12,18,24) & shan_meta$mouse < 16,c("Shannon","mouse","Age_mo")] %>% pivot_wider(names_from = Age_mo, values_from = Shannon)
shan_meta_sig$Young <- (shan_meta_sig$`6`+ shan_meta_sig$`12`)/2
shan_meta_sig$Old <- (shan_meta_sig$`18` + shan_meta_sig$`24`)/2

#highlight outlier mouse 17
highlight_mouse <- "17"

# Measure significance
p <- t.test(shan_meta_sig$Old,shan_meta_sig$Young, paired = TRUE)$p.value

if(p > 0.001){
  if(p > 0.01){
    if(p > 0.05){
      p_annotation <- "ns"
    }else{p_annotation <- paste0("\U2731")}
  }else{p_annotation <- paste0("\U2731","\U2731")}
}else{p_annotation <- paste0("\U2731","\U2731","\U2731")}

# Spaghetti plot with mean overlay
p1 <- ggplot(shan_meta, aes(x = Age_mo, y = Shannon, group = mouse)) +
  geom_line(aes(color = mouse == highlight_mouse)) +
  geom_point(aes(color = mouse == highlight_mouse)) +
  scale_color_manual(values = c("FALSE" = rgb(0, 0, 0, 0.15), "TRUE" = "#a8432c"),guide = "none") +
  labs(x = "Age (Months)", y = "Shannon Diversity") +
  theme_minimal() +
  annotate("text",x = 15,y = 5.45,label = p_annotation, size = 4, vjust = 0) +
  scale_y_continuous(limits = c(3.5,5.5), expand = c(0,0),guide = guide_axis(cap = "upper")) +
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
ggsave("SFig_1A.svg", plot = p1,bg = "transparent",width = 4.4, height = 4)

##
##
## Individual level trends in Shannon diversity
##
##

mouse.s <- unique(meta.s$mouse)
shan.s <- data.frame(MouseID = mouse.s, Coeff = NA, Logp = NA)

for (m in mouse.s) {
  shan_meta.m <- shan_meta[shan_meta$mouse %in% m,]
  lm.m <- lm(Shannon ~ Age_mo,shan_meta.m)
  coeff.m <- as.numeric(lm.m$coefficients["Age_mo"])
  logp.m <- log10(summary(lm.m)$coefficients["Age_mo", "Pr(>|t|)"])
  
  shan.s[shan.s$MouseID %in% m,"Coeff"] <- coeff.m
  shan.s[shan.s$MouseID %in% m,"Logp"] <- logp.m
}

##
## Plotting results (Supplementary Figure 1B)
##

# Export Raw data
write.csv(shan.s, "SFig1B_Individualtrends.csv")
#shan.s <- read.csv("SFig1B_Individualtrends.csv", header = TRUE, row.names = 1, check.names = FALSE)

# Regression Coefficients 
p2 <- ggplot(shan.s, aes(x = Coeff, y = -Logp)) +
  geom_vline(xintercept = 0, color = "black", alpha = 0.3, linetype = "dashed") +                
  geom_point(alpha = 1,aes(color = MouseID == highlight_mouse)) +
  scale_color_manual(values = c("FALSE" = rgb(0, 0, 0), "TRUE" = "#a8432c"),guide = "none") +
  labs(x = "Regression Coefficient", y = expression(-log[10](p))) +
  theme_bw() +
  #scale_y_continuous(limits = c(0,2), expand = c(0,0)) +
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
        legend.box.background = element_rect(fill = "transparent"))

print(p2)
ggsave("SFig_1B.svg", plot = p2, width = 4.4, height = 4)

##
## Plotting results (Supplementary Figure 1C)
##

p3 <- ggplot(shan_meta, aes(Age_mo, Shannon)) +
  geom_point(alpha=0.8, color = "#a8432c")+
  geom_smooth(method = "lm", se = TRUE, color = '#6f3d2e', fill = "#8b4c39", size = 0.6, alpha = 0.15)+
  stat_poly_eq(
    aes(label = paste(..eq.label..,..p.value.label.., sep = "~~~")),
    formula = y ~ x,
    parse = TRUE,
    label.x = "center",   
    label.y = "bottom")+
  facet_wrap(~ mouse, nrow = 3, ncol = 4)+
  labs(x = "Age (months)", y = "Shannon Diversity") +
  theme_bw() +
  #scale_y_continuous(limits = c(1.5,5), expand = c(0,0)) +
  scale_x_continuous(breaks = c(6,12,18,24),expand = expansion(mult = 0.05)) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        # Bold axis titles
        axis.title.x = element_text(size = 10,margin = margin(t = 13)),
        axis.title.y = element_text(size = 10,margin = margin(r = 13)),
        # Bold tick labels
        axis.text.x  = element_text(size = 10),
        axis.text.y  = element_text(size = 10),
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
ggsave("SFig_1C.svg", plot = p3, width = 10, height = 6.6, bg = 'transparent')  












