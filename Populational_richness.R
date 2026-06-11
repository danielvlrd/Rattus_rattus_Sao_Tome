
## read 

long <- read.csv("D:/MIST/Rats/Article/Remake/long_table_correct.csv")

# load libraries

library(iNEXT)
library(tidyverse)
library(ggplot2)

############################### general iNEXT (asymptotic richness)

iNext<- list() 
iNext <- c(length(unique(long$sample)),
           sort(as.vector(with(long, tapply(sample, id, FUN = function(x) length(unique(x))))), decreasing = TRUE))
OTUS.NEXT <- iNEXT(iNext, datatype = "incidence_freq")

## general by season

diet_22 <- dplyr::filter(long, year== 2022)
diet_23 <- dplyr::filter(long, year== 2023)

iNext<- list() 
iNext$y2022 <- c(length(unique(diet_22$sample)),
                 sort(as.vector(with(diet_22, tapply(sample, id, FUN = function(x) length(unique(x))))), decreasing = TRUE))
iNext$y2023 <- c(length(unique(diet_23$sample)),
                 sort(as.vector(with(diet_23, tapply(sample, id, FUN = function(x) length(unique(x))))), decreasing = TRUE))
OTUS.NEXT <- iNEXT(iNext, datatype = "incidence_freq")

inext <- estimateD(iNext, q = 0, datatype = "incidence_freq", base="coverage",
                   level=0.93, conf=0.95, nboot = 9999)
inext

############################### plot iNEXT by year

inext$Assemblage[inext$Assemblage == "y2022"] <- "Dry"
inext$Assemblage[inext$Assemblage == "y2023"] <- "Wet"

plot <- ggplot(inext, aes(Assemblage, qD)) +   
  geom_point() +
  geom_errorbar(aes(ymin = qD.LCL, ymax = qD.UCL), width = 0.3) + 
  ylab("OTU richness") +
  theme(plot.title = element_text(size=8),
        axis.text.x = element_text(color = "black", size = 8, angle = 90, vjust = 0.4),
        axis.title.x = element_blank(),
        axis.title.y = element_text(color = "black", size = 8),
        axis.text.y = element_text(color = "black", size = 8),
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        panel.background = element_blank()) +
  theme(plot.title = element_text(hjust = 0.5))+
  scale_y_continuous(limit=c(0,300), breaks=seq(0,300,50),
                     expand = c(0,0))

ggsave(filename = "D:/MIST/Rats/Article/Remake/Figures/TNWseason.jpg",
       plot, width = 2, height = 2.5, dpi = 400)

############################### iNEXT BY LAND USE 

##### filter by land-use

diet_p <- dplyr::filter(long, habitat== "palm")
diet_c <- dplyr::filter(long, habitat== "cacao")
diet_v <- dplyr::filter(long, habitat== "community")
diet_f <- dplyr::filter(long, habitat== "forest")

iNext<- list() 
iNext$palm <- c(length(unique(diet_p$sample)), 
                sort(as.vector(with(diet_p, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))
iNext$cacao <- c(length(unique(diet_c$sample)), 
                 sort(as.vector(with(diet_c, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))
iNext$village <- c(length(unique(diet_v$sample)), 
                   sort(as.vector(with(diet_v, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))
iNext$forest <- c(length(unique(diet_f$sample)), 
                  sort(as.vector(with(diet_f, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))

OTUS.NEXT <- iNEXT(iNext, datatype = "incidence_freq")

inext <- estimateD(iNext, q = 0, datatype = "incidence_freq", base="coverage",
                   level=0.88, conf=0.95, nboot = 999)

############################### plot iNEXT by land-use

inext$Assemblage[inext$Assemblage == "cacao"] <- "Cacao"
inext$Assemblage[inext$Assemblage == "palm"] <- "Palm"
inext$Assemblage[inext$Assemblage == "forest"] <- "Forest"
inext$Assemblage[inext$Assemblage == "village"] <- "Village"

inext$Assemblage <- factor(inext$Assemblage,
                           levels=c("Forest","Cacao",
                                    "Palm", "Village"))

inext

plot <- ggplot(inext, aes(Assemblage, qD)) +   
  geom_point() +
  geom_errorbar(aes(ymin = qD.LCL, ymax = qD.UCL), width = 0.3) + 
  ylab("Population diet richness") +
  theme(plot.title = element_text(size=8),
        axis.text.x = element_text(color = "black", size = 8, angle = 90, vjust = 0.4),
        axis.title.x = element_blank(),
        axis.title.y = element_text(color = "black", size = 8),
        axis.text.y = element_text(color = "black", size = 8),
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        panel.background = element_blank()) +
  theme(plot.title = element_text(hjust = 0.5))+
  scale_y_continuous(limit=c(0,300), breaks=seq(0,300,50),
                     expand = c(0,0))

ggsave(filename = "D:/MIST/Rats/Article/Remake/Figures/TNWhabitat.jpg",
       plot, width = 4, height = 2.5, dpi = 400)

############################### iNEXT BY LAND USE AND YEAR

##### filter by land-use

diet_p2 <- dplyr::filter(long, habitat== "palm" & year == 2022)
diet_c2 <- dplyr::filter(long, habitat== "cacao" & year == 2022)
diet_v2 <- dplyr::filter(long, habitat== "community" & year == 2022)
diet_f2 <- dplyr::filter(long, habitat== "forest" & year == 2022)

diet_p3 <- dplyr::filter(long, habitat== "palm" & year == 2023)
diet_c3 <- dplyr::filter(long, habitat== "cacao" & year == 2023)
diet_v3 <- dplyr::filter(long, habitat== "community" & year == 2023)
diet_f3 <- dplyr::filter(long, habitat== "forest" & year == 2023)

iNext<- list() 
iNext$palm_22 <- c(length(unique(diet_p2$sample)), 
                sort(as.vector(with(diet_p2, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))
iNext$cacao_22 <- c(length(unique(diet_c2$sample)), 
                 sort(as.vector(with(diet_c2, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))
iNext$village_22 <- c(length(unique(diet_v2$sample)), 
                   sort(as.vector(with(diet_v2, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))
iNext$forest_22 <- c(length(unique(diet_f2$sample)), 
                  sort(as.vector(with(diet_f2, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))

iNext$palm_23 <- c(length(unique(diet_p3$sample)), 
                sort(as.vector(with(diet_p3, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))
iNext$cacao_23 <- c(length(unique(diet_c3$sample)), 
                 sort(as.vector(with(diet_c3, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))
iNext$village_23 <- c(length(unique(diet_v3$sample)), 
                   sort(as.vector(with(diet_v3, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))
iNext$forest_23 <- c(length(unique(diet_f3$sample)), 
                  sort(as.vector(with(diet_f3, tapply(sample, otu, FUN = function(x) length(unique(x))))), decreasing = TRUE))

OTUS.NEXT <- iNEXT(iNext, datatype = "incidence_freq")

inext <- estimateD(iNext, q = 0, datatype = "incidence_freq", base="coverage",
                   level=0.87, conf=0.95, nboot = 999)

############################### plot 

inext$landuse <- NA
inext$season <- NA

inext$landuse[inext$Assemblage %in% c("cacao_22","cacao_23")] <- "Cacao"
inext$landuse[inext$Assemblage %in% c("palm_22","palm_23")] <- "Palm"
inext$landuse[inext$Assemblage %in% c("forest_22","forest_23")] <- "Forest"
inext$landuse[inext$Assemblage %in% c("village_22","village_23")] <- "Village"

inext$season[inext$Assemblage %in% c("cacao_22","palm_22", "forest_22", "village_22")] <- "Dry"
inext$season[inext$Assemblage %in% c("cacao_23","palm_23", "forest_23", "village_23")] <- "Wet"

inext$landuse <- factor(inext$landuse,
                           levels=c("Forest","Cacao",
                                    "Palm", "Village"))
inext$season <- factor(inext$season,
                        levels=c("Dry", "Wet"))

inext

plot <- ggplot(inext, aes(landuse, qD, color = season)) +   
  geom_point(position = position_dodge(width = 0.5)) +
  geom_errorbar(aes(ymin = qD.LCL, ymax = qD.UCL), 
                width = 0.3,
                position = position_dodge(width = 0.5)) + 
  ylab("Population diet richness") +
  theme(plot.title = element_text(size = 8),
        axis.text.x = element_text(color = "black", size = 8, angle = 90, vjust = 0.4),
        axis.title.x = element_blank(),
        axis.title.y = element_text(color = "black", size = 8),
        axis.text.y = element_text(color = "black", size = 8),
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        panel.background = element_blank()) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(limits = c(0, 200), breaks = seq(0, 300, 50),
                     expand = c(0, 0)) +
  scale_color_manual(values = c("grey80", "grey50"))

ggsave(filename = "D:/MIST/Rats/Article/Remake/new/results/TNWhabitat_int2.jpg",
       plot, width = 4, height = 2.5, dpi = 400)
