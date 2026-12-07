# Merged Pathway Figures for all three cohorts
# Setting working directory
setwd("C:/Users/Nivedhitha/OneDrive - Indian Institute of Science/Documents/P2_Selection/Manuscript/Manuscript V3 (Nature Aging Brief Communication)/Codes/Pathway_Figures")

#Load required libraries
library(readr)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(tidyr)
library(stringr)
library(scales)
library(grid)

# Pathways exclusive to F2
# load datasets
Pathways_F2_1 <- read.csv("Pathways_F2_1_annotated.csv",row.names = 1) %>% select("Superclass2")
Pathways_F2_2 <- read.csv("Pathways_F2_2_annotated.csv",row.names = 1) %>% select("Superclass2")
#Pathways_F2_3 <- read.csv("Pathways_F2_3.csv",row.names = 1)

# Count number of pathways in each group
Pathways_F2_1$Count <- 1
Pathways_F2_2$Count <- 1

Pathways_F2_1_sum <- Pathways_F2_1 %>% group_by(Superclass2) %>% summarise(across(where(is.numeric), ~ sum(.x, na.rm = TRUE)))
Pathways_F2_2_sum <- Pathways_F2_2 %>% group_by(Superclass2) %>% summarise(across(where(is.numeric), ~ sum(.x, na.rm = TRUE)))

# Merge
Pathways_F2_merged <- Pathways_F2_1_sum %>% full_join(Pathways_F2_2_sum,by = "Superclass2")
colnames(Pathways_F2_merged) <- c("Process","cohort1","cohort2F")
Pathways_F2_merged <- as.data.frame(Pathways_F2_merged[!is.na(Pathways_F2_merged$Process),])
Pathways_F2_merged[is.na(Pathways_F2_merged)] = 0

# Clean count. Remove rows with double entries and add counts to respective rows
Pathways_F2_merged_clean <- Pathways_F2_merged %>%
  separate_longer_delim(cols = Process, delim = "&&") %>%
  mutate(Process = str_squish(Process)) %>%
  group_by(Process) %>%
  summarise(across(where(is.numeric),~ sum(.x, na.rm = TRUE)), .groups = "drop")

# Export
write.csv(Pathways_F2_merged_clean,"Pathways_F2.csv")

# Select top five most abundant processes

bold_processes <- c(
  "Amino Acid Biosynthesis",
  "Carbohydrate Degradation",
  "Cofactor, Carrier, and Vitamin Biosynthesis",
  "Fermentation",
  "Inorganic Nutrient Metabolism"
)

# Prepare the data
plot_df <- Pathways_F2_merged_clean %>%
  pivot_longer(cols = c(cohort1, cohort2F), names_to = "Cohort", values_to = "N_pathways") %>%
  mutate(Cohort = factor(Cohort,levels = c("cohort1", "cohort2F"),labels = c("1", "2F")))

# Preserve the original process order
process_levels <- rev(unique(plot_df$Process[order(rownames(plot_df))]))
plot_df <- plot_df %>% mutate(Process = factor(Process,levels = process_levels))

# One row per process for custom right-side labels
label_df <- tibble(Process = factor(process_levels,levels = process_levels),
  label = str_wrap(as.character(process_levels),width = 50),
  fontface = ifelse(as.character(process_levels) %in% bold_processes,"bold","plain"))

# Heatmap
heatmap_plot <- ggplot(plot_df,aes(x = Cohort,y = Process,fill = N_pathways)) +
  # Heatmap tiles
  geom_tile(width = 0.92,height = 0.92,colour = "white",linewidth = 0.18) +
  # Right-side process labels
  geom_text(data = label_df,
    aes(x = 2.65,y = Process,label = label,fontface = fontface),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 0.5,
    family = "Arial",
    size = 2.55,
    lineheight = 0.85,
    colour = "#2F2927"
  ) +
  
  # Ivory-to-muted-red scale
  scale_fill_gradientn(
    colours = c(
      "#FFF8F7",
      "#F4DEDA",
      "#E7BDB7",
      "#CD9189",
      "#AA625D",
      "#813F3E"
    ),
    limits = c(
      0,
      max(plot_df$N_pathways, na.rm = TRUE)
    ),
    breaks = scales::pretty_breaks(n = 5),
    labels = scales::label_number(accuracy = 1),
    name = "Number of pathways",
    na.value = "#F1F1F1",
    guide = guide_colourbar(
      direction = "horizontal",
      title.position = "top",
      title.hjust = 0,
      barwidth = unit(30, "mm"),
      barheight = unit(2.5, "mm"),
      ticks = TRUE,
      frame.colour = "#4A403B",
      frame.linewidth = 0.2
    )
  ) +
  
  # Two cohort columns
  scale_x_discrete(name = "Cohort",limits = c("1", "2F"),labels = c("1" = "1","2F" = "2F"),expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_fixed(ratio = 1,clip = "off",expand = FALSE) +
  labs(x = "Cohort",y = NULL) +
  theme_minimal(base_size = 8,base_family = "Arial") +
  theme(
    panel.grid = element_blank(),
    # Hide the default y-axis labels
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y = element_blank(),
    # Cohort labels
    axis.text.x = element_text(
      colour = "#2F2927",
      face = "bold",
      size = 8,
      margin = margin(
        t = 3,
        unit = "pt"
      )
    ),
    
    axis.title.x = element_text(
      colour = "#2F2927",
      face = "bold",
      size = 8,
      margin = margin(
        t = 7,
        unit = "pt"
      )
    ),
    
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),

    # Compact horizontal legend
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "left",
    
    legend.title = element_text(colour = "#2F2927",face = "bold",size = 6.5),
    legend.text = element_text(colour = "#2F2927",size = 5.5),
    legend.key.width = unit(2.5,"mm"),
    legend.key.height = unit(2,"mm"),
    legend.spacing.x = unit(0.5,"mm"),
    legend.margin = margin(t = 0,r = 0,b = 0,l = 0,unit = "mm"),
    
    # Extra right-side space for wrapped labels
    plot.margin = margin(t = 4,r = 22,b = 4,l = 4,unit = "mm"),
    plot.background = element_rect(fill = "white",colour = NA),
    panel.background = element_rect(fill = "white",colour = NA),
    legend.background = element_rect(fill = "white",colour = NA)
  )

heatmap_plot

ggsave(
  "Fig_2D.pdf",
  heatmap_plot,
  width = 115,
  height = 210,
  units = "mm",
  device = cairo_pdf,
  bg = "transparent"
)

ggsave(
  "Fig_2D.svg",
  heatmap_plot,
  width = 115,
  height = 210,
  units = "mm",
  bg = "transparent"
)
