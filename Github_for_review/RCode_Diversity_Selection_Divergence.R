# Manuscript Title : 'Weakened Host Control Underlays the Increase in Alpha Diversity seen in Healthy Aging'

# Set working directory
setwd("C:/Users/Nivedhitha/OneDrive - Indian Institute of Science/Documents/P2_Selection/Manuscript/Manuscript V4 (Nature Aging Brief Communication)/Codes/Diversity_Selection_Divergence")

# Load relevent libraries
library(readxl)
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(dplyr)

# Load Diversity, Selection values and Divergence for all three cohorts
# Diversity
Diversity_1 <- read.csv("Diversity_1.csv", header = TRUE) %>% select(-c("Young","Old")) %>% pivot_longer(cols = everything(), names_to = "Age", values_to = "Diversity",names_prefix = "X",names_transform = list(Age = as.numeric)) %>% mutate(Age = round(Age))
Diversity_2F <- read.csv("Diversity_2F.csv", header = TRUE) %>% select(-c("Young","Old")) %>% pivot_longer(cols = everything(), names_to = "Age", values_to = "Diversity",names_prefix = "X",names_transform = list(Age = as.numeric)) %>% mutate(Age = round(Age))
Diversity_2M <- read.csv("Diversity_2M.csv", header = TRUE) %>% select(-c("Young","Old")) %>% pivot_longer(cols = everything(), names_to = "Age", values_to = "Diversity",names_prefix = "X",names_transform = list(Age = as.numeric)) %>% mutate(Age = round(Age))

# Selection Strengths
Selection_1 <- read.csv("Selection_Strength_1.csv", header = TRUE) %>% select(c("Age_mo","mean")) %>% set_names(c("Age","Selection"))  
Selection_2F <- read.csv("Selection_Strength_2F.csv", header = TRUE) %>% select(c("Age_mo","mean")) %>% set_names(c("Age","Selection")) 
Selection_2M <- read.csv("Selection_Strength_2M.csv", header = TRUE) %>% select(c("Age_mo","mean")) %>% set_names(c("Age","Selection")) 

# Divergence
Divergence_2F <- read.csv("Divergence_2F.csv", header = TRUE) %>% select(c("previous_age","divergence_previous")) %>% set_names(c("Age","Divergence")) %>% mutate(Cohort = "2F", Age = as.factor(Age))
Divergence_2F_mean <- Divergence_2F %>% group_by(Age) %>% summarise(Divergence = mean(Divergence)) %>% mutate(Age = as.numeric(levels(Age)))
Divergence_2M <- read.csv("Divergence_2M.csv", header = TRUE) %>% select(c("previous_age","divergence_previous")) %>% set_names(c("Age","Divergence")) %>% mutate(Cohort = "2M", Age = as.factor(Age))
Divergence_2M_mean <- Divergence_2M %>% group_by(Age) %>% summarise(Divergence = mean(Divergence)) %>% mutate(Age = as.numeric(levels(Age)))

# 
# Correlation between Fold Change in Diversity and Selection (Extended Fig. 6A)
#

# Fold Change: (Del(Y - O)/Y) 
# Here Y values are average of 6 and 12 months. O values are average of 18 and 24 months

p1_df <- data.frame(Cohort = c("1", "2F", "2M"),
                    RC_Diversity = NA,
                    RC_Selection = NA)

for (c in unique(p1_df$Cohort)) {
  
  # Measure Fold Change in Diversity
  data_div <- get(paste0("Diversity_",c)) %>% as.data.frame()
  p1_df[p1_df$Cohort %in% c,"RC_Diversity"] <- abs(mean(data_div[data_div$Age %in% c(18,24),"Diversity"]) - mean(data_div[data_div$Age %in% c(6,12),"Diversity"]))/mean(data_div[data_div$Age %in% c(6,12),"Diversity"]) 
  
  # Masure Fold Change in Selection
  data_sel <- get(paste0("Selection_",c)) %>% as.data.frame()
  p1_df[p1_df$Cohort %in% c,"RC_Selection"] <- abs(mean(data_sel[data_sel$Age %in% c(18,24),"Selection"]) - mean(data_sel[data_sel$Age %in% c(6,12),"Selection"]))/mean(data_sel[data_sel$Age %in% c(6,12),"Selection"]) 
}

# Fit linear regression model
p1_lm <- lm(data = p1_df, RC_Diversity ~ RC_Selection)

# One-tailed p-value: coefficient is greater than zero
p1_lm.t <- summary(p1_lm)$coefficients["RC_Selection", "t value"]
p1_lm.df <- df.residual(p1_lm)

# One-tailed p-value: coefficient is greater than zero
p1_lm.p <- pt(p1_lm.t, df = p1_lm.df, lower.tail = FALSE)

p1_annotation <- paste0(sprintf("y = %.2f + %.2fx", as.numeric(p1_lm$coefficients["(Intercept)"]), as.numeric(p1_lm$coefficients["RC_Selection"])),"     p",paste0(" = ", sprintf("%.3f", p1_lm.p)))

p1 <- ggplot(p1_df, aes(x = RC_Selection, y = RC_Diversity))+
  geom_point(size = 3,alpha = 0.9,color = "#A85441")+
  geom_abline(slope = as.numeric(p1_lm$coefficients["RC_Selection"]), intercept = as.numeric(p1_lm$coefficients["(Intercept)"]), linetype = "dashed", color = "#8F4F49")+
  labs(x = "Relative Decrease in Selection", y = "Relative Increase in Diversity")+
  annotate("text",x = Inf, y = -Inf, label = p1_annotation,size = 5,hjust = 1.15,vjust = -1, color = "black" )+ 
  scale_x_continuous(limits = c(0.2,0.8))+
  scale_y_continuous(limits = c(0.,0.20), breaks = c(0.00,0.05,0.10,0.15,0.20))+
  theme_bw() +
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

p1
ggsave("Fig_6A.svg", plot = p1, width = 4.4, height = 4.2)


#
# Divergence in Cohort 2F and Cohort 2M (Extended Fig. 6B)
#

p2_df <- rbind(Divergence_2F,Divergence_2M) %>% mutate(Age = factor(Age,levels = c(6,12,18)), Cohort = factor(Cohort)) %>% mutate(Group = paste0(Cohort,"_",Age))

comparisons = list(c("2F_6","2M_6"),c("2F_12","2M_12"),c("2F_18","2M_18"),c("2F_6","2F_18"),c("2M_6","2F_18"))
comp_p = data.frame(comp = 1:length(comparisons), p = NA, annotation = NA, groups = NA)

for (c in comparisons) {
  
  comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"groups"] <- paste0(c[1],"_",c[2])
  
  # Subset points
  group_1 <- p2_df[p2_df$Group %in% c[1],"Divergence"]
  group_2 <- p2_df[p2_df$Group %in% c[2],"Divergence"]

  if(paste0(c[1],"_",c[2]) %in% c("2F_6_2F_18")) {
    p <- t.test(group_1,group_2, paired = TRUE, alternative = "less")$p.value
  } else {
    p <- t.test(group_1,group_2, paired = FALSE, alternative = "less")$p.value
  }
  
  comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"p"] <- p
  
  if(p > 0.001){
    if(p > 0.01){
      if(p > 0.05){
        comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- "ns"
      }else{comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- paste0("\U2731")}
    }else{comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- paste0("\U2731","\U2731")}
  }else{comp_p[comp_p$comp %in% which(sapply(comparisons, function(x) identical(x,c))),"annotation"] <- paste0("\U2731","\U2731","\U2731")}
}



p2 <- ggplot(p2_df,aes(x = Age,y = Divergence,fill = Cohort,color = Cohort)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.65, linewidth = 0.5, fill = "transparent", position = position_dodge(width = 0.5), width = 0.4) +
  geom_point(aes(color = Cohort),position = position_dodge(width = 0.5),size = 2,alpha = 0.75) +
  annotate("text", x = 1, y = 27.8, label = comp_p$annotation[1], size = 2.8)+
  annotate("text", x = 2, y = 27.8, label = comp_p$annotation[2], size = 2.8)+
  annotate("text", x = 3, y = 27.8, label = comp_p$annotation[3], size = 2.8)+
  annotate("text", x = 2, y = 29, label = comp_p$annotation[4], size = 2.8)+
  annotate("text", x = 2, y = 30, label = comp_p$annotation[5], size = 2.8, color = "#A85441")+
  scale_fill_manual(values = c("2F" = "black", "2M" = "#A85441")) +
  scale_color_manual(values = c("2F" = "black", "2M" = "#A85441"))+
  theme_bw() +
  labs(
    x = "Interval (Months)",
    y = "Temporal Variability"
  )+
  scale_y_continuous(lim = c(18,30),guide = guide_axis(cap = "both"), breaks = c(18,21,24,27,30)) +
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

p2
ggsave("Fig_6B.svg", plot = p2, width = 7, height = 4)

