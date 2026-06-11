
###############################################################
## 1. LOAD PACKAGES
###############################################################
library(dplyr)
library(tidyr)
library(vegan)
library(ggplot2)
library(mvabund)
library(vegan)

long <- read.csv("D:/MIST/Rats/Article/Remake/long_table_correct.csv")

###############################################################
## 2. PREPARE COMMUNITY MATRIX (wide binary)
###############################################################
# 'long' must have columns: sample, id (prey), station, habitat, year

long <- long[which(long$station != "DIVA"),] #### remove DIVA because it only 3 samples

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

# Extract community matrix (only prey items)
comm <- wide[, 5:ncol(wide)]

info2 <- info %>% group_by(station, year) %>% 
  filter(row_number() == 1) %>% select(station, habitat, year)

comm2 <- comm[,which(colSums(comm) > 3)]
samp <- info[which(rowSums(comm2) > 0),]
comm2 <- comm2[which(rowSums(comm2) > 0),]

### SIMPLIFIED function to calculate z-scores - ONE set of null communities per input matrix

meandist <- function(x) mean(vegdist(x, "jaccard"))

r1.c0_fixed <- function(data, sim, land, year) {
  
  # Remove species with no occurrences
  valid_species <- which(colSums(data) > 0)
  species_data <- data[, valid_species, drop = FALSE]
  
  # Create null models and calculate z-scores
  Null.AM.r1 <- vegan::nullmodel(species_data, method = "r1")
  Null.AM.c0 <- vegan::nullmodel(species_data, method = "c0")
  Null.AM.r1 <- simulate(Null.AM.r1, nsim = sim)
  Null.AM.c0 <- simulate(Null.AM.c0, nsim = sim)
  
  r1 <- oecosimu(Null.AM.r1, meandist)
  c0 <- oecosimu(Null.AM.c0, meandist)
  
  # Create output
  out <- data.frame(
    locality = NA,
    land.use = land,
    season = year,
    mean = r1$statistic,
    r1.z = r1$oecosimu$z,
    r1.mean = r1$oecosimu$means,
    c0.z = c0$oecosimu$z, 
    c0.mean = c0$oecosimu$means
  )
  
  return(out)
}

##### Calculate Z-scores

out <- data.frame(
  locality = NA,
  land.use = NA,
  season = NA,
  mean = NA,
  r1.z = NA,
  r1.mean = NA,
  c0.z = NA, 
  c0.mean = NA
)

which

for (i in 1:length(unique(samp$station))) {
  
  temp <- comm2[which(samp$station == unique(samp$station)[i]),]
  out.t <- r1.c0_fixed(temp[which(rowSums(temp) > 0),],
                       999,
                       unlist(unique(samp[which(samp$station == unique(samp$station)[i]),"habitat"])[1]),
                       "both")
  out.t[,1] <- unique(samp$station)[i]
  out <- rbind(out, out.t)
  
  for (j in 1:2) {
    
    temp <- comm2[which(samp$station == unique(samp$station)[i] & samp$year == (2021+j)),]
    out.t <- r1.c0_fixed(temp[which(rowSums(temp) > 0),],
                         999, 
                         unlist(unique(samp[which(samp$station == unique(samp$station)[i]),"habitat"])[1]),
                         (2021+j))
    out.t[,1] <- unique(samp$station)[i]
    out <- rbind(out, out.t)
    
  }
  
}

out

##### Plot

library(tidyverse)

out2 <- out %>%
  filter(!is.na(locality)) %>%
  pivot_longer(
    cols = c(r1.z, c0.z),
    names_to = "metric",
    values_to = "z"
  ) %>%
  mutate(metric = recode(metric,
                         "r1.z" = "Richness difference",
                         "c0.z" = "Replacement"))

out2 <- out2[which(out2$season != "both"),]

# Define your custom colors (using original names from data)
custom_colors <- c(
  "forest" = "#66a61e",
  "cacao" = "#d95f02",
  "palm" = "#7570b3",
  "community" = "#87ceeb"
)

# Rename the labels in the plot
beta_plot <- ggplot(out2,
       aes(x = z,
           y = reorder(locality, z),
           color = land.use,
           shape = season)) +
  
  geom_vline(xintercept = c(-1.96, 1.96),
             linetype = "dashed") +
  
  geom_point(size = 3) +
  
  facet_wrap(~metric, scales = "free_x") +
  
  scale_color_manual(values = custom_colors,
                     name = "Land-use type",
                     labels = c("Cocoa", "Village", "Forest", "Palm")) +
  
  scale_shape_discrete(name = "Season",
                       labels = c("Dry", "Wet")) +
  
  theme_bw()

ggsave(filename = "D:/MIST/Rats/Article/Remake/new/results/beta.jpg",
       beta_plot, width = 6, height = 6, dpi = 400)
