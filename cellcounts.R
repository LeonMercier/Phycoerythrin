library(dplyr)
library(readr)
library(forcats)
library(tibble)
library(knitr)
library(ggplot2)
library(car)
library(multcompView)

##### IMPORT AND CLEANUP DATA #####
#Header reads first row as variable names, dec defines decimal separator so numeric values are detected correctly, fill=TRUE handles missing values
cellData <- read.table("cellCounts.csv", header = TRUE, dec = ",", sep = "\t", fill = TRUE)

#rename factor levels
cellData <- mutate(cellData, strain = fct_recode(strain, 
                                                 "R. sp. 0194" = "0194",
                                                 "C. pyrenoidifera (CCAP 979/61)" = "C. ovata",
                                                 "C. pyrenoidifera (NIVA 2/81)" = "C. pyrenoidifera",
                                                 "R. salina" = "757",
                                                 "P. sulcata" = "PS",
                                                 "C. mesostigmatica" = "CM",
                                                 "C. sp. CPCC 336" = "CPCC 336",
                                                 "C. sp. K-1876" = "K-1876"))

# remove strains that we will not analyse
cellData <- subset(cellData, !strain %in% c("C. mesostigmatica", "R. sp. 0194", "C. sp. K-1876"))

#order factor levels alphabetically
cellData$strain <- factor(cellData$strain, levels = sort(levels(cellData$strain)))

# calculate real cell densities from cell counts
cellData <- mutate(cellData, cells_muL = totalCellsCounted / squaresCounted)
cellData <- mutate(cellData, realCells_muL = cells_muL * dilutionFactor)
cellData <- mutate(cellData, realCells_mL = realCells_muL * 1000)

# convert data for day 0, taking into account the dilution that happened during inoculation (45 ml / 445 ml)
cellData <- mutate(cellData, realCells_mL = case_when(replicate == "ymppi" ~ realCells_mL * (45 / 445), replicate != "ymppi" ~ realCells_mL))
cellData <- mutate(cellData, realCells_muL = case_when(replicate == "ymppi" ~ realCells_muL * (45 / 445), replicate != "ymppi" ~ realCells_muL))

#log transformation
cellData <- mutate(cellData, log10RealCellsML = log(realCells_mL,10))

#tidyverse verbs used on a grouped dataframe automatically act on the groups
cellData <- group_by(cellData, day, strain)

#averages and standard deviations
cellDataSmr <- summarise(cellData, avgCellsML = mean(realCells_mL), sdCellsML = sd(realCells_mL), log10avgCellsML = mean(log10RealCellsML),
                      avgPerMicroliter = mean(realCells_muL), sdPerMicroliter = sd(realCells_muL))

##### PLOT cellcounts over time #####
#modifying the current theme, which will be applied to all subsequent graphs
LineSize <- 1
LineSizeMinor <- 1

theme_update(
  plot.background = element_blank(),
  panel.background = element_blank(),
  plot.margin = margin(5, 5, 5, 5, "pt"),
  axis.line = element_line(colour = "black"),
  axis.text = element_text(colour = "black", size = 10),
  axis.text.x = element_text(angle = 45, hjust = 1),
  axis.ticks = element_line(colour = "black"),
  legend.position = "bottom",
  panel.border = element_blank()
)

ggplot(data = subset(cellDataSmr, strain %in% c("R. salina", "P. sulcata")), 
  mapping = aes(x = day, y = avgCellsML, group = strain, color = strain)) + 
  geom_line(size = LineSize) +
  geom_point(mapping = aes(shape=strain), size = LineSize*4) +
  scale_shape_manual(values = c(0:2), guide = guide_legend(nrow = 4)) +
  labs(y = "cells mL⁻¹", x = "Day") +
  scale_color_brewer(aesthetics = c("colour","fill"), palette = "Set1")
ggsave("plots/cellcounts-marine.tiff")
 
ggplot(data = subset(cellDataSmr, strain %in% c("R. salina",  "P. sulcata")),
  mapping = aes(x = day, y = log10avgCellsML, group = strain, color = strain)) + 
  geom_line(size = LineSize) +
  geom_point(mapping = aes(shape = strain), size = LineSize*4) +
  scale_shape_manual(values = c(0:2), guide = guide_legend(nrow = 4)) +
  labs(y = "log10 cells mL⁻¹", x = "Day") +
  scale_color_brewer(aesthetics = c("colour","fill"), palette = "Set1")
ggsave("plots/cellcounts-marine-log.tiff")

ggplot(data = subset(cellDataSmr, !strain %in% c("R. salina",  "P. sulcata")), 
  mapping = aes(x = day, y = avgCellsML, group = strain, color = strain)) +
  geom_line(size = LineSize) +
  geom_point(mapping = aes(shape=strain), size = LineSize*4) +
  scale_shape_manual(values = c(5:10,15:20), guide = guide_legend(nrow = 4)) +
  labs(y = "cells mL⁻¹", x = "Day") +
  scale_color_brewer(aesthetics = c("colour","fill"),palette = "Paired")
  ggsave("plots/cellcounts-freshwater.tiff")
  
ggplot(data = subset(cellDataSmr, !strain %in% c("R. salina",  "P. sulcata",  "C. ozolinii", "C. sp. CPCC 336")), 
         mapping = aes(x = day, y = avgCellsML, group = strain, color = strain)) +
    #mapping = aes(x = day, y = avgCellsML)) + 
    geom_line(size = LineSize) +
    geom_point(mapping = aes(shape=strain), size = LineSize*4) +
    scale_shape_manual(values = c(5:10,15:20), guide = guide_legend(nrow = 4)) +
    labs(y = "cells mL⁻¹", x = "Day") +
    scale_color_brewer(aesthetics = c("colour","fill"),palette = "Paired")
ggsave("plots/cellcounts-freshwater-slow.tiff")  

ggplot(data = subset(cellDataSmr, !strain %in% c("R. salina",  "P. sulcata")),
       mapping = aes(x = day, y = log10avgCellsML, group = strain, color = strain)) + 
  geom_line(size = LineSize) +
  geom_point(mapping = aes(shape=strain), size = LineSize*4) +
  scale_shape_manual(values = c(5:10,15:20), guide = guide_legend(nrow = 4)) +
  labs(y = "log10 cells mL⁻¹", x = "Day") +
  scale_color_brewer(aesthetics = c("colour","fill"),palette = "Paired")
ggsave("plots/cellcounts-freshwater-log.tiff")

ggplot(data = cellDataSmr,
       mapping = aes(x = day, y = avgCellsML, group = strain, color = strain)) +
  geom_line(size = LineSize) +
  geom_point(mapping = aes(shape=strain), size = LineSize*4) +
  scale_shape_manual(values = c(5:10,15:20), guide = guide_legend(nrow = 4)) +
  labs(y = "cells mL⁻¹", x = "Day") +
  scale_color_brewer(aesthetics = c("colour","fill"), palette = "Paired")
ggsave("plots/cellcounts-all.tiff")

ggplot(data = subset(cellDataSmr, !strain %in% c("R. salina",  "P. sulcata",  "C. ozolinii", "C. sp. CPCC 336")), 
       mapping = aes(x = day, y = avgCellsML, group = strain, color = strain)) +
  geom_line(size = LineSize) +
  geom_point(mapping = aes(shape=strain), size = LineSize*4) +
  scale_shape_manual(values = c(5:10,15:20), guide = guide_legend(nrow = 4)) +
  labs(y = "cells mL⁻¹", x = "Day") +
  scale_color_brewer(aesthetics = c("colour","fill"),palette = "Paired")
ggsave("plots/cellcounts-freshwater-slow.tiff")  

ggplot(data = cellDataSmr, 
       mapping = aes(x = day, y = log10avgCellsML, group = strain, color = strain)) + 
  geom_line(size = LineSize) +
  geom_point(mapping = aes(shape=strain), size = LineSize*4) +
  scale_shape_manual(values = c(5:10,15:20), guide = guide_legend(nrow = 4)) +
  labs(y = "log10 cells mL⁻¹", x = "Day") +
  scale_color_brewer(aesthetics = c("colour","fill"),palette = "Paired") 
ggsave("plots/cellcounts-all-log.tiff")


##### maximum cell densities #####
#find maximum cell concentrations for each strain
maxCellsSmr <- group_by(cellDataSmr, strain, .add = FALSE) 
# by default top_n acts on groups finding the top n lines in each group
maxCellsSmr <- top_n(maxCellsSmr, n=1, wt = avgCellsML) 

maxCellData <- filter(cellData,
                      (strain %in% c("R. salina", "P. sulcata") && day == 10) |
                      (strain %in% c("C. marssonii", "C. pyrenoidifera (CCAP 979/61)") && day == 11) |
                      (strain %in% c("C. sp. CPCC 336", "C. ozolinii", "C. lundii") & day == 14) |
                      (strain %in% c("C. curvata", "C. erosa") & day == 15) |
                      (strain %in% c("C. pyrenoidifera (NIVA 2/81)") & day == 18))

# check assumption of equal variances
print(leveneTest(realCells_muL ~ strain, data = maxCellData)) # high p-value => no evidence of differing variances
# do ANOVA and inspect it
aov <- aov(realCells_muL ~ strain, data = maxCellData)
print(summary(aov))
par(mfrow = c(1,2))
plot(aov, c(1,2))
# pairwise comparison
tukey <- TukeyHSD(aov)
# generate labels from pairwise comparison
mclCMUL <- as.data.frame(multcompLetters(tukey[[1]][,4])["Letters"]) %>% rownames_to_column() 

# join data with letters
maxCellsSmr <- inner_join(maxCellsSmr, mclCMUL, by = c("strain" = "rowname"))
# alphabetic order
maxCellsSmr <- arrange(maxCellsSmr, strain)
# print as a table in cells per µl
print(kable(select(maxCellsSmr, strain, day, avgPerMicroliter, sdPerMicroliter, Letters), format.args = list(digits = 3)))

# Plot in cells per mL
ggplot(data = maxCellsSmr) +
geom_col(mapping = aes(x = strain, y = avgCellsML), colour = "black", fill = "gray") + 
  geom_errorbar(mapping = aes(x = strain, ymin = avgCellsML - sdCellsML, ymax = avgCellsML + sdCellsML), color = "black", width = 0.2) +
  geom_text(aes(x = strain, y = avgCellsML + sdCellsML + 10e4, label = mclCMUL$Letters)) +
  labs(y = "cells mL⁻¹", x = "")
ggsave("plots/cellcounts-MAX-all-labels.tiff")

