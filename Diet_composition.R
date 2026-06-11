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

###############################################################
## 2. PREPARE COMMUNITY MATRIX (wide binary) - COMPACT VERSION
###############################################################

comm <- long %>%
  distinct(sample, id, station, habitat, year) %>%
  mutate(present = 1) %>%
  pivot_wider(id_cols = c(sample, station, habitat, year), 
              names_from = id, values_from = present, values_fill = 0)

sample_size <- comm %>% dplyr::count(station, year)

comm2 <- comm %>%
  dplyr::select(sample, station, habitat, year, where(~ is.numeric(.) && sum(.) > 3)) %>%
  dplyr::filter(rowSums(dplyr::select(., where(is.numeric))) > 0)

# Add habitat back (assuming each station-year has consistent habitat)
comm_grouped <- comm2 %>%
  group_by(station, year) %>%
  summarise_if(is.numeric, sum) %>%
  ungroup() %>%
  # Add habitat by joining with original data (taking one value per station-year)
  left_join(
    comm2 %>% distinct(station, year, habitat),
    by = c("station", "year")
  ) %>%
  left_join(sample_size, by = c("station", "year")) %>%
  # Reorder columns: station, habitat, year, n, then everything else
  dplyr::select(station, habitat, year, n, everything())

#################
###### 
#################


## remove DIVA

comm_grouped <- comm_grouped[-which(comm_grouped$station == "DIVA"),]
#comm_grouped <- comm_grouped[-which(comm_grouped$station == "BOSU"),]

#######

# Extract response matrix (species data)
response_mat <- as.matrix(comm_grouped[, 5:ncol(comm_grouped)])

# Run the model
mod <- manyglm(
  response_mat ~ habitat * factor(year) + offset(log(n)), 
  data = comm_grouped, 
  family = "negative.binomial"
)

anova_mod <- anova.manyglm(
  mod,
  p.uni = "adjusted",
  resamp = "pit.trap",
  nBoot = 1000,
  show.time = "all",  # Optional: shows progress
  test = "LR"          # Optional: Likelihood Ratio test (default)
)

# Check results
print(anova_mod)

# See which species drive the significant effects
anova_mod$uni.test  # Univariate test results per species
anova_mod

###### extract and save results

# Multivariate table (already in anova_mod$table)
multivariate_results <- anova_mod$table

# Add term names as a column
multivariate_results$term <- rownames(multivariate_results)

# Reorder columns
multivariate_results <- multivariate_results[, c("term", "Res.Df", "Df.diff", "Dev", "Pr(>Dev)")]

# Calculate effect size (R²) for each term
# Total deviance is the Dev of the first term? Actually need to compute properly
# For multivariate, the R² for each term = Dev(term) / (Dev(term) + residual deviance)
# Residual deviance is from the last row

# Get residual deviance (last row's Dev is NA, need to compute from model)
residual_deviance_total <- sum(deviance(mod))
total_deviance <- anova_mod$table[!is.na(anova_mod$table$Dev), "Dev"]
total_deviance_sum <- sum(total_deviance, na.rm = TRUE) + residual_deviance_total

# Add effect size to multivariate results
multivariate_results$effect_size <- NA
for(i in 1:nrow(multivariate_results)) {
  if(!is.na(multivariate_results$Dev[i])) {
    multivariate_results$effect_size[i] <- multivariate_results$Dev[i] / total_deviance_sum
  }
}

# Add significance stars
multivariate_results$sig <- ifelse(multivariate_results$`Pr(>Dev)` < 0.001, "***",
                                   ifelse(multivariate_results$`Pr(>Dev)` < 0.01, "**",
                                          ifelse(multivariate_results$`Pr(>Dev)` < 0.05, "*",
                                                 ifelse(multivariate_results$`Pr(>Dev)` < 0.1, ".", "ns"))))

# Univariate p-values (rows = terms, columns = OTUs)
uni_p_values <- anova_mod$uni.p

# Univariate test statistics
uni_test <- anova_mod$uni.test

# OTU names
otu_names <- colnames(uni_p_values)

# Term names
term_names <- rownames(uni_p_values)

# Convert to long format data frame
univariate_results <- do.call(rbind, lapply(term_names, function(term) {
  data.frame(
    term = term,
    otu = otu_names,
    deviance = unname(uni_test[term, ]),
    p_value = unname(uni_p_values[term, ]),
    stringsAsFactors = FALSE
  )
}))

# Add significance stars
univariate_results$sig <- ifelse(univariate_results$p_value < 0.001, "***",
                                 ifelse(univariate_results$p_value < 0.01, "**",
                                        ifelse(univariate_results$p_value < 0.05, "*",
                                               ifelse(univariate_results$p_value < 0.1, ".", "ns"))))

# Remove rows where term is "(Intercept)" (not interesting)
univariate_results <- univariate_results[univariate_results$term != "(Intercept)", ]

# ========================================
# VIEW RESULTS
# ========================================

cat("\n=== MULTIVARIATE RESULTS ===\n")
print(multivariate_results)

cat("\n=== UNIVARIATE RESULTS (first 20 rows) ===\n")
print(head(univariate_results, 20))

# ========================================
# SAVE RESULTS
# ========================================

write.csv(multivariate_results, "D:/MIST/Rats/Article/Remake/new/results/mvabund_full_multivariate.csv", row.names = FALSE)
write.csv(univariate_results, "D:/MIST/Rats/Article/Remake/new/results/mvabund_full_univariate.csv", row.names = FALSE)

###################
###################
###################

##### post_hoc for interaction
comm_grouped$habitat_year <- interaction(comm_grouped$habitat, comm_grouped$year, sep = "_")

# Fit model and run pairwise comparisons
mod_pairwise <- manyglm(response_mat ~ habitat_year, data = comm_grouped, family = "negative.binomial")
pairwise_results <- anova(mod_pairwise, pairwise.comp = ~ habitat_year, resamp = "pit.trap", nBoot = 500, p.uni = "adjusted")

# Show results
print(pairwise_results)

# Extract significant pairs
sig_pairs <- which(pairwise_results$pairwise$p.value < 0.05, arr.ind = TRUE)
if(length(sig_pairs) > 0) {
  cat("\n=== SIGNIFICANT COMPARISONS ===\n")
  for(k in 1:nrow(sig_pairs)) {
    cat(rownames(pairwise_results$pairwise$p.value)[sig_pairs[k,1]], "vs", 
        colnames(pairwise_results$pairwise$p.value)[sig_pairs[k,2]], 
        ": p =", round(pairwise_results$pairwise$p.value[sig_pairs[k,1], sig_pairs[k,2]], 4), "\n")
  }
} else {
  cat("\nNo significant pairwise comparisons (p < 0.05)\n")
}

###############
## Post-hoc for habitat
###############
library(mvabund)

hab <- as.factor(comm_grouped$habitat)
pairs <- combn(unique(hab), 2, simplify = FALSE)

results_list <- lapply(pairs, function(p) {
  
  idx <- hab %in% p
  sr <- response_mat[idx, colSums(response_mat[idx, , drop = FALSE]) > 0, drop = FALSE]
  sh <- droplevels(hab[idx])
  n_offset <- as.numeric(comm_grouped$n[idx])
  
  mod <- manyglm(sr ~ sh + offset(log(n_offset)), family = "negative.binomial")
  mod_null <- manyglm(sr ~ 1 + offset(log(n_offset)), family = "negative.binomial")
  
  a <- anova.manyglm(mod, p.uni = "adjusted", resamp = "pit.trap", nBoot = 500, test = "LR")
  
  # === MULTIVARIATE RESULTS ===
  multivariate_row <- a$table["sh", ]
  
  # CORRECT R² using multivariate deviance from anova table
  deviance_explained_multivariate <- multivariate_row$Dev
  residual_deviance <- sum(deviance(mod))
  total_multivariate_deviance <- deviance_explained_multivariate + residual_deviance
  r2_correct <- deviance_explained_multivariate / total_multivariate_deviance
  
  overall <- data.frame(
    pair = paste(p, collapse = " vs "),
    n_samples = nrow(sr),
    n_otus = ncol(sr),
    p_value = multivariate_row$`Pr(>Dev)`,
    deviance_explained = deviance_explained_multivariate,
    effect_size = r2_correct,
    stringsAsFactors = FALSE
  )
  
  # === UNIVARIATE RESULTS (no correction) ===
  uni_p_values <- a$uni.p["sh", ]
  
  null_dev_otu <- deviance(mod_null)
  full_dev_otu <- deviance(mod)
  r2_otu <- (null_dev_otu - full_dev_otu) / null_dev_otu
  
  per_otu <- data.frame(
    pair = paste(p, collapse = " vs "),
    otu = names(uni_p_values),
    p_value = unname(uni_p_values),
    effect_size = unname(r2_otu),
    null_deviance = unname(null_dev_otu),
    deviance_explained = unname(null_dev_otu - full_dev_otu),
    residual_deviance = unname(full_dev_otu),
    stringsAsFactors = FALSE
  )
  
  # NO P-VALUE ADJUSTMENT for univariate
  per_otu$sig <- ifelse(per_otu$p_value < 0.05, "*", "ns")
  
  return(list(overall = overall, per_otu = per_otu))
})

# Combine results
results_overall <- do.call(rbind, lapply(results_list, `[[`, "overall"))
results_per_otu <- do.call(rbind, lapply(results_list, `[[`, "per_otu"))

# Adjust overall p-values (across pairs)
results_overall$p_adj <- p.adjust(results_overall$p_value, method = "holm")
results_overall$sig <- ifelse(results_overall$p_adj < 0.05, "***", "ns")

# Remove row names
rownames(results_overall) <- NULL
rownames(results_per_otu) <- NULL

# View
cat("\n=== OVERALL RESULTS ===\n")
print(results_overall)

cat("\n=== PER OTU RESULTS (first 20 rows) ===\n")
print(head(results_per_otu, 20))

# Optional: Save to CSV
write.csv(results_overall, "D:/MIST/Rats/Article/Remake/new/results/mvabund_post_hoc_multivariate.csv", row.names = FALSE)
write.csv(results_per_otu, "D:/MIST/Rats/Article/Remake/new/results/mvabund_post_hoc_univariate.csv", row.names = FALSE)

