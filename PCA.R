
long <- read.csv("D:/MIST/Rats/Article/Remake/long_table_correct.csv")

###############################################################
## 1. LOAD PACKAGES
###############################################################
library(dplyr)
library(tidyr)
library(vegan)
library(ggplot2)
library(mvabund)
library(vegan)

###############################################################
## 2. PREPARE COMMUNITY MATRIX (wide binary)
###############################################################
# 'long' must have columns: sample, id (prey), station, habitat, year

wide <- long %>%
  dplyr::mutate(value = 1) %>% 
  dplyr::select(sample, id, value) %>%
  dplyr::distinct() %>%
  tidyr::pivot_wider(
    names_from = id,
    values_from = value,
    values_fill = list(value = 0)
  )

# Add sample info (assuming one habitat/year/station per sample)
info <- long %>%
  dplyr::group_by(sample) %>%
  dplyr::slice(1) %>%
  dplyr::select(sample, station, habitat, year)

wide <- merge(info, wide, by = "sample")

#wide <- wide[which(wide$station != "DIVA"),]

# Extract community matrix (only prey items)
comm <- wide[, 5:ncol(wide)]

###############################################################
## 3. TRANSFORM AND ORDINATE
###############################################################
# Hellinger transform (for binary data, reduces zero-inflation effect)
hel <- decostand(comm, "hellinger")

# Perform PCA using prcomp (center and scale = TRUE)
pca <- prcomp(hel, center = TRUE, scale. = FALSE)

# Extract PCA scores for samples
scores_pca <- as.data.frame(pca$x)
scores_pca$habitat <- wide$habitat
scores_pca$year <- wide$year

scores_pca[which(scores_pca$habitat == "cacao"),"habitat"] <- "Cacao"
scores_pca[which(scores_pca$habitat == "forest"),"habitat"] <- "Forest"
scores_pca[which(scores_pca$habitat == "palm"),"habitat"] <- "Palm"
scores_pca[which(scores_pca$habitat == "community"),"habitat"] <- "Village"

# First, ensure station is included in scores_pca
scores_pca$station <- wide$station  # add station info to scores

centroids <- scores_pca %>%
  group_by(station, habitat) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

# Define your custom colors
custom_colors <- c(
  "Forest" = "#66a61e",
  "Cacao" = "#d95f02",
  "Palm" = "#7570b3",
  "Village" = "#87ceeb"
)

scores_pca$habitat <- factor(
  scores_pca$habitat,
  levels = c("Forest", "Cacao", "Palm", "Village")
)

PCA_hybrid <- ggplot(scores_pca, aes(x = PC1, y = PC2, color = habitat)) +
  geom_point(size = 1.5, alpha = 0.3) +
  stat_ellipse(aes(group = habitat), level = 0.68, linewidth = 0.8) +
  geom_text(data = centroids, aes(label = station), 
            size = 3, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = custom_colors) +
  theme_minimal() +
  labs(
    x = paste0("PC1 (", round(summary(pca)$importance[2,1]*100, 1), "%)"),
    y = paste0("PC2 (", round(summary(pca)$importance[2,2]*100, 1), "%)"),
    color = "Land-use type"
  )

# Define custom colors for 2022 and 2023
custom_colors_seas <- c(
  "Dry" = "#e41a1c",  # Bright red
  "Wet" = "#377eb8"   # Bright blue
)

scores_pca[which(scores_pca$year == 2022),"year"] <- "Dry"
scores_pca[which(scores_pca$year == 2023),"year"] <- "Wet"

# Create the plot
PCA_seas <- ggplot(scores_pca, aes(x = PC1, y = PC2, color = as.character(year))) +
  geom_point(size = 1.5, alpha = 0.3) +
  stat_ellipse(aes(group = as.character(year)), level = 0.68, linewidth = 0.8) +
  scale_color_manual(values = custom_colors_seas) +
  theme_minimal() +
  labs(
    x = paste0("PC1 (", round(summary(pca)$importance[2,1]*100, 1), "%)"),
    y = paste0("PC2 (", round(summary(pca)$importance[2,2]*100, 1), "%)"),
    color = "Season"
  )

# Add labels directly in plot_grid
library(cowplot)
PCA_hybrid_adj <- PCA_hybrid + theme(legend.position = "bottom")
PCA_seas_adj <- PCA_seas + theme(legend.position = "bottom")

combined_plot <- plot_grid(PCA_hybrid_adj, PCA_seas_adj,
                           labels = c("A", "B"),
                           label_size = 16,
                           label_fontface = "bold")
combined_plot

ggsave(filename = "D:/MIST/Rats/Article/Remake/new/results/PCA_full.jpg",
       combined_plot, width = 8, height = 4, dpi = 400)




