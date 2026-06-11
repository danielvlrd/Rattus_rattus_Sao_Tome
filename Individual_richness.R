
library(tidyverse)
## read 

long <- read.csv("D:/MIST/Rats/Article/Remake/long_table_correct.csv")

## check richness

rich <- data.frame(sample = unique(long$sample),
                   richness = NA)

for (i in 1:nrow(rich)) {
  
  rich$richness[i] <- length(unique(long[which(long$sample == rich$sample[i]), "id"]))
}

## add info 

info <- dplyr::select(long, sample, habitat, station, year) %>% group_by(sample) %>% filter(row_number() == 1)

rich <- merge(info, rich, by = "sample")

nrow(rich[which(rich$richness < 6 & rich$richness > 1),])/383

mean(rich$richness)
sd(rich$richness)

######### check which fit is better

library(AER)
library(MASS)

rich$habitat <- as.factor(rich$habitat)
rich$habitat <- relevel(as.factor(rich$habitat), ref = "forest")  # Ensure reference category

#install.packages("glmmTMB", repos = "https://cloud.r-project.org")
library(glmmTMB)
library(lme4)

library(glmmTMB)

nbinom <- glmmTMB(richness ~ habitat * year, data = rich, family = nbinom2)

### negative binomial is better

summary(nbinom)

library(multcomp)

car::Anova(nbinom)
model_null <- glmmTMB(richness ~ 1, data = rich, family = nbinom2)
anova(model_null, nbinom)

library(emmeans)

# Pairwise comparisons for habitat (averaged over years)
habitat_pairs <- emmeans(nbinom, pairwise ~ habitat, type = "response")
habitat_pairs$contrasts

# Or with Tukey adjustment
habitat_pairs_tukey <- emmeans(nbinom, pairwise ~ habitat, adjust = "tukey")
summary(habitat_pairs_tukey$contrasts)

###### random with sites

nbinom_glmm1 <- glmmTMB(richness ~ habitat * year + (1 | station), data = rich, family = nbinom2)
car::Anova(nbinom_glmm1)
habitat_pairs1 <- emmeans(nbinom_glmm1, pairwise ~ habitat, type = "response")
habitat_pairs1$contrasts
emmeans(nbinom_glmm1, pairwise ~ habitat)

nbinom_glmm2 <- glmmTMB(richness ~ habitat * year + (1 | station:year), data = rich, family = nbinom2)
car::Anova(nbinom_glmm2)
habitat_pairs2 <- emmeans(nbinom_glmm2, pairwise ~ habitat, type = "response")
habitat_pairs2$contrasts
### mean

mean(rich[which(rich$habitat == "forest"),"richness"])
sd(rich[which(rich$habitat == "forest"),"richness"])

mean(rich[which(rich$habitat == "cacao"),"richness"])
sd(rich[which(rich$habitat == "cacao"),"richness"])

mean(rich[which(rich$habitat == "palm"),"richness"])
sd(rich[which(rich$habitat == "palm"),"richness"])

mean(rich[which(rich$habitat == "community"),"richness"])
sd(rich[which(rich$habitat == "community"),"richness"])

# 2022

mean(rich[which(rich$habitat == "forest" & rich$year == 2022),"richness"])
sd(rich[which(rich$habitat == "forest" & rich$year == 2022),"richness"])

mean(rich[which(rich$habitat == "cacao" & rich$year == 2022),"richness"])
sd(rich[which(rich$habitat == "cacao" & rich$year == 2022),"richness"])

mean(rich[which(rich$habitat == "palm" & rich$year == 2022),"richness"])
sd(rich[which(rich$habitat == "palm" & rich$year == 2022),"richness"])

mean(rich[which(rich$habitat == "community" & rich$year == 2022),"richness"])
sd(rich[which(rich$habitat == "community" & rich$year == 2022),"richness"])

# 2023

mean(rich[which(rich$habitat == "forest" & rich$year == 2023),"richness"])
sd(rich[which(rich$habitat == "forest" & rich$year == 2023),"richness"])

mean(rich[which(rich$habitat == "cacao" & rich$year == 2023),"richness"])
sd(rich[which(rich$habitat == "cacao" & rich$year == 2023),"richness"])

mean(rich[which(rich$habitat == "palm" & rich$year == 2023),"richness"])
sd(rich[which(rich$habitat == "palm" & rich$year == 2023),"richness"])

mean(rich[which(rich$habitat == "community" & rich$year == 2023),"richness"])
sd(rich[which(rich$habitat == "community" & rich$year == 2023),"richness"])

###### PLOT

rich$habitat <- as.character(rich$habitat)

rich[which(rich$habitat == "cacao"),"habitat"] <- "Cacao"
rich[which(rich$habitat == "forest"),"habitat"] <- "Forest"
rich[which(rich$habitat == "community"),"habitat"] <- "Village"
rich[which(rich$habitat == "palm"),"habitat"] <- "Palm"

rich$habitat <- factor(rich$habitat,
                        levels=c("Forest","Cacao",
                                 "Palm", "Village"))

ind_rich <- ggplot(rich, aes(habitat, richness, fill = as.character(year))) + 
  geom_violin() +
  stat_summary(aes(group = year), 
               fun = "mean", 
               geom = "point", 
               shape = 23, 
               color = "black", 
               fill = "black", 
               size = 3, 
               position = position_dodge(width = 0.9)) +
  ylab("Individual diet richness") +
  theme(plot.title = element_text(size=10, face = "bold", hjust = 0.5),
        axis.text.x = element_text(color = "black", size = 8, vjust = 0.4, angle = 90),
        axis.title.x = element_blank(),
        axis.title.y = element_text(color = "black", size = 8),
        axis.text.y = element_text(color = "black", size = 8),
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        panel.background = element_blank(),
        legend.title = element_text(color = "black", size = 8, face = "bold"),
        legend.text = element_text(color = "black", size = 8),
        legend.key.height= unit(0.4, 'cm'),
        legend.key.width= unit(0.4, 'cm'))+
  labs(fill = "Season")+
  scale_fill_manual(values = c("2022" = "grey80", "2023" = "grey50"),
                    labels = c("2022" = "Dry", "2023" = "Wet"))

ggsave(filename = "D:/MIST/Rats/Article/Remake/new/results/ind_rich2.jpg",
       ind_rich, width = 4, height = 3, dpi = 400)

### remove outliers oof richness

quantile(rich[which(rich$habitat == "forest" & rich$year == 2022), "richness"])
quantile(rich[which(rich$habitat == "forest" & rich$year == 2023), "richness"])

median(rich[which(rich$habitat == "forest" & rich$year == 2022), "richness"])
median(rich[which(rich$habitat == "forest" & rich$year == 2023), "richness"])
mean(rich[which(rich$habitat == "forest" & rich$year == 2022), "richness"])
mean(rich[which(rich$habitat == "forest" & rich$year == 2023), "richness"])

length(which(rich$richness < 4 & rich$habitat == "forest" & rich$year == 2022))/length(which(rich$habitat == "forest" & rich$year == 2022))
length(which(rich$richness < 4 & rich$habitat == "forest" & rich$year == 2023))/length(which(rich$habitat == "forest" & rich$year == 2023))
length(which(rich$richness == 4 & rich$habitat == "forest" & rich$year == 2022))/length(which(rich$habitat == "forest" & rich$year == 2022))
length(which(rich$richness == 4 & rich$habitat == "forest" & rich$year == 2023))/length(which(rich$habitat == "forest" & rich$year == 2023))

quantile(rich[which(rich$habitat == "palm" & rich$year == 2022), "richness"])
quantile(rich[which(rich$habitat == "palm" & rich$year == 2023), "richness"])

median(rich[which(rich$habitat == "palm" & rich$year == 2022), "richness"])
median(rich[which(rich$habitat == "palm" & rich$year == 2023), "richness"])
mean(rich[which(rich$habitat == "palm" & rich$year == 2022), "richness"])
mean(rich[which(rich$habitat == "palm" & rich$year == 2023), "richness"])

length(which(rich$richness < 3 & rich$habitat == "palm" & rich$year == 2022))/length(which(rich$habitat == "palm" & rich$year == 2022))
length(which(rich$richness < 3 & rich$habitat == "palm" & rich$year == 2023))/length(which(rich$habitat == "palm" & rich$year == 2023))
length(which(rich$richness == 3 & rich$habitat == "palm" & rich$year == 2022))/length(which(rich$habitat == "palm" & rich$year == 2022))
length(which(rich$richness == 3 & rich$habitat == "palm" & rich$year == 2023))/length(which(rich$habitat == "palm" & rich$year == 2023))


quantile(rich$richness, 0.99)

#####

nrow(rich[which(rich$habitat == "palm" & rich$richness < 4 & rich$richness > 1),])/nrow(rich[which(rich$habitat == "palm"),])
