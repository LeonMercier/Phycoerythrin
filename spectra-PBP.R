library(dplyr)
library(readr)
library(forcats)
library(tibble)
library(knitr)
library(ggplot2)
library(stringr)
library(car)
library(multcompView)
library(ggpmisc) # for stat_peaks()

##### IMPORT DATA OF CELL CONCENTRATIONS #####
# fill=TRUE handles missing values
cellData <- read.table("cellCounts.csv", header = TRUE, dec = ",", sep = "\t", fill = TRUE)

#rename factor levels
cellData <- mutate(cellData, strain = fct_recode(strain, 
                                                 "R. sp. 0194" = "0194",
                                                 "C. pyrenoidifera\n(CCAP 979/61)" = "C. ovata",
                                                 "C. pyrenoidifera\n(NIVA 2/81)" = "C. pyrenoidifera",
                                                 "R. salina" = "757",
                                                 "P. sulcata" = "PS",
                                                 "C. mesostigmatica" = "CM",
                                                 "C. sp. CPCC 336" = "CPCC 336",
                                                 "C. sp. K-1876" = "K-1876"))

# remove strains that we will not analyse
cellData <- subset(cellData, !strain %in% c("C. mesostigmatica", "R. sp. 0194", "R. lacustris", "C. sp. K-1876"))

#order factor levels alphabetically
cellData$strain <- factor(cellData$strain, levels = sort(levels(cellData$strain)))

# calculate real cell densities from cell counts
cellData <- mutate(cellData, cells_muL = totalCellsCounted / squaresCounted)
cellData <- mutate(cellData, realCells_muL = cells_muL * dilutionFactor)
cellData <- mutate(cellData, realCells_mL = realCells_muL * 1000)

# convert data for day 0, taking into account the dilution that happened during inoculation (45 ml / 445 ml)
cellData <- mutate(cellData, realCells_mL = case_when(replicate == "ymppi" ~ realCells_mL * (45 / 445), replicate != "ymppi" ~ realCells_mL))
cellData <- mutate(cellData, realCells_muL = case_when(replicate == "ymppi" ~ realCells_muL * (45 / 445), replicate != "ymppi" ~ realCells_muL))

#tidyverse verbs used on a grouped dataframe automatically act on the groups
cellData <- group_by(cellData, day, strain)

# keep only last day of measurements
cellData <- subset(cellData, (strain %in% c("C. ozolinii", "C. pyrenoidifera\n(NIVA 2/81)", "C. sp. CPCC 336") & day == 19) | 
                     (strain %in% c("C. curvata", "C. erosa", "C. lundii", "C. marssonii", "C. pyrenoidifera\n(CCAP 979/61)") & day == 15) |
                     strain %in% c("R. salina", "P. sulcata") & day == 10)

##### IMPORT DRY WEIGHT DATA #####
dwData <- read.table("dw.csv", header = TRUE, dec = ",", sep = ";")
#factorize
dwData$strain <- factor(dwData$strain, ordered = FALSE)
# change level names
dwData <- mutate(dwData, strain = fct_recode(strain,
                                             "R. sp. 0194" = "194",
                                             "C. pyrenoidifera\n(CCAP 979/61)" = "C. ovata",
                                             "C. pyrenoidifera\n(NIVA 2/81)" = "C. pyrenoidifera",
                                             "R. salina" = "757",
                                             "P. sulcata" = "PS",
                                             "C. mesostigmatica" = "CM",
                                             "C. sp. CPCC 336" = "CPCC 336"))

#remove strains not to be analyzed
dwData <- subset(dwData, !strain %in% c("R. sp. 0194", "R. lacustris", "C. sp. K-1876", "C. mesostigmatica"))

# alphabetic order
dwData$strain <- factor(dwData$strain, levels = sort(levels(dwData$strain)))

#tidyverse verbs used on a grouped dataframe automatically act on the groups
dwData <- group_by(dwData, strain)

##### IMPORT ABSORBANCE DATA #####
## the spectra for each strain and replicate are stored as individual files
# discover files from directory
files <- list.files(path = "./spectra", pattern = "*.csv", full.names = TRUE)

#allocate tibble for spectral data
absData <- tibble(strain = character(length = 36), replicate = character(length = 36), 
                  abs750 = double(length = 36), 
                  abs548 = double(length = 36), 
                  abs565 = double(length = 36),
                  abs645 = double(length = 36),
                  abs564 = double(length = 36), 
                  abs592 = double(length = 36),
                  abs455 = double(length = 36)
                  )

# go through all the files
for (i in seq_along(files)) {
  #strain and replicate info from first row
  name <- (read_lines(files[i], n_max = 1))
  name <- (str_sub(name, 2, -2)) #remove semicolons from start and end
  name <- str_extract_all(name, boundary("word")) #split string on the dash
  absData[i,1] <- name[[1]][1] #strain
  absData[i,2] <- name[[1]][2] #replicate
  
  #absorbance data
  spectrum <- read_csv2(files[i], na = "", skip = 2, col_types = "dd_", col_names = c("Wavelength", "Absorbance"))
  absData[i, 3] <- filter(spectrum, Wavelength == 750)$Absorbance
  absData[i, 4] <- filter(spectrum, Wavelength == 548)$Absorbance
  absData[i, 5] <- filter(spectrum, Wavelength == 565)$Absorbance
  absData[i, 6] <- filter(spectrum, Wavelength == 645)$Absorbance
  absData[i, 7] <- filter(spectrum, Wavelength == 564)$Absorbance
  absData[i, 8] <- filter(spectrum, Wavelength == 592)$Absorbance
  absData[i, 9] <- filter(spectrum, Wavelength == 455)$Absorbance
}

#scatter correction is done by substracting the absorbance at 750 nm
absData <- mutate(absData, 
                            abs548 = abs548 - abs750,
                            abs565 = abs565 - abs750,
                            abs645 = abs645 - abs750)

# change level names
absData <- mutate(absData, strain = fct_recode(strain,
                                             "C. erosa" = "Cero",
                                             "C. curvata" = "Ccur",
                                             "C. lundii" = "Clund",
                                             "C. marssonii" = "Cmars",
                                             "C. pyrenoidifera\n(CCAP 979/61)" = "Cova",
                                             "C. ozolinii" = "Cozo",
                                             "C. pyrenoidifera\n(NIVA 2/81)" = "Cpyre",
                                             "C. sp. CPCC 336" = "CPCC336",
                                             "R. salina" = "757",
                                             "P. sulcata" = "PS"
                                             )
                  )

#alphabetic order
absData$strain <- factor(absData$strain, levels = sort(levels(absData$strain)))

#join cell concentrations and absorbance
allData <- inner_join(absData, cellData)

#join DW
allData <- inner_join(allData, dwData)

## remove strains with phycocyanin or with not enough biomass
allData <- subset(allData, strain != "C. mesostigmatica")

##### CALCULATE PBP CONCENTRATION #####
#calculate PB concentration according to Cunninham et al. 2019

# constants
Cun_e = 567000 # 5.67 x 10^5 L * mol-1 * cm-1 
Cun_mw = 45000 
d = 2 # path length in cm
Vbuffer = 0.008
Vsample = 0.01
cf = 1e12 # conversion factor x*10^12
#result is in pg per cell

#pg /L Cunningham
allData <- mutate(allData, Cun_cPBP_pg.L = case_when(strain %in% c("R. salina", "P. sulcata") ~ (abs548/(Cun_e*d))*Cun_mw*(Vbuffer/Vsample)*cf,
                                                     TRUE ~ (abs565/(Cun_e*d))*Cun_mw*(Vbuffer/Vsample)*cf
                                            )
                )

allData <- mutate(allData, Cun_cPBP_pg.cell = Cun_cPBP_pg.L / (realCells_mL*1000)) # pg / cell
allData <- mutate(allData, Cun_cPBP_mg.L = Cun_cPBP_pg.L / 10e9 ) # mg /L
allData <- mutate(allData, Cun_cPBP.mg.day.L = Cun_cPBP_mg.L / day) # mg/l/d
allData <- mutate(allData, Cun_cPBP_mg.gDW = Cun_cPBP_mg.L / gL) # mg/g DW

allData <- group_by(allData, strain)

#calculate means and sd
allDataSmr <- summarise(allData, 
                   Cun_avg_cPBP_pg.L = mean(Cun_cPBP_pg.L), Cun_sd_cPBP_pg.L = sd(Cun_cPBP_pg.L),
                   Cun_avg_cPBP_pg.cell = mean(Cun_cPBP_pg.cell), Cun_sd_cPBP_pg.cell = sd(Cun_cPBP_pg.cell),
                   Cun_avg_cPBP_mg.L = mean(Cun_cPBP_mg.L), Cun_sd_cPBP_mg.L = sd(Cun_cPBP_mg.L),
                   Cun_avg_cPBP.mg.day.L = mean(Cun_cPBP.mg.day.L), Cun_sd_cPBP.mg.day.L = sd(Cun_cPBP.mg.day.L),
                   Cun_avg_cPBP_mg.g = mean(Cun_cPBP_mg.gDW), Cun_sd_cPBP_mg.g = sd(Cun_cPBP_mg.gDW),
                   
                   avgDW = mean(gL), sdDW = sd(gL),
                   avgCells.mL = mean(realCells_mL), sdCells.mL = sd(realCells_mL)
                   )

##### ANALYSIS #####
# PBP mg / L 
print(leveneTest(Cun_cPBP_mg.L ~ strain, data = allData)) # high p-value => no evidence of differing variances
aov <- aov(Cun_cPBP_mg.L ~ strain, data = allData)
print(summary(aov))
par(mfrow = c(1,2))
plot(aov, c(1,2))
tukey <- TukeyHSD(aov)
# turning the named list into a data frame so that we can use arrange to alphabeticize it
mclMGL <- as.data.frame(multcompLetters(tukey[[1]][,4])["Letters"]) %>% rownames_to_column() %>% arrange(rowname)

# mg / L / d 
print(leveneTest(Cun_cPBP.mg.day.L ~ strain, data = allData)) 
aov <- aov(Cun_cPBP.mg.day.L ~ strain, data = allData)
print(summary(aov))
par(mfrow = c(1,2))
plot(aov, c(1,2))
tukey <- TukeyHSD(aov)
mclMGDL <- as.data.frame(multcompLetters(tukey[[1]][,4])["Letters"]) %>% rownames_to_column() %>% arrange(rowname)

# mg / g DW 
print(leveneTest(Cun_cPBP_mg.gDW ~ strain, data = allData)) 
aov <- aov(Cun_cPBP_mg.gDW ~ strain, data = allData)
print(summary(aov))
par(mfrow = c(1,2))
plot(aov, c(1,2))
tukey <- TukeyHSD(aov)
mclMGG <- as.data.frame(multcompLetters(tukey[[1]][,4])["Letters"]) %>% rownames_to_column() %>% arrange(rowname)

# pg/cell
print(leveneTest(Cun_cPBP_pg.cell ~ strain, data = allData))
aov <- aov(Cun_cPBP_pg.cell ~ strain, data = allData)
print(summary(aov))
par(mfrow = c(1,2))
plot(aov, c(1,2))
tukey <- TukeyHSD(aov)
mclPGCELL <- as.data.frame(multcompLetters(tukey[[1]][,4])["Letters"]) %>% rownames_to_column() %>% arrange(rowname)

##### GRAPHS #####
#this theme will be applied to all subsequent graphs
theme_update(
             plot.background = element_blank(),
             panel.background = element_blank(),
             plot.margin = margin(5, 5, 5, 5, "pt"),
             axis.line = element_line(colour = "black"),
             axis.text = element_text(colour = "black", size = 10),
             axis.text.x = element_text(angle = 45, hjust = 1),
             axis.ticks = element_line(colour = "black"),
             panel.border = element_blank()
             )
columnGrey <- "grey60"
par(mfrow = c(1,1))

##### Cunningham
# plot of PC concentrations as mg/L
ggplot(data = allDataSmr) +
  geom_col(mapping = aes(x = strain, y = Cun_avg_cPBP_mg.L), fill = columnGrey) +
  geom_errorbar(mapping = aes(x = strain, ymin = Cun_avg_cPBP_mg.L - Cun_sd_cPBP_mg.L, ymax = Cun_avg_cPBP_mg.L + Cun_sd_cPBP_mg.L), color = "black", width = 0.2) +
  geom_text(aes(x = strain, y = Cun_avg_cPBP_mg.L + Cun_sd_cPBP_mg.L + 0.060, label = mclMGL$Letters)) +
  scale_y_continuous(expand = expansion(mult = c(0, .1))) + #eliminates space between bars and bottom axis
  labs(y = "mg L⁻¹", x = "") +
ggsave("./plots/cPBP_mg.L.tiff")

# plot of PC production as mg/L/day
ggplot(data = allDataSmr) +
  geom_col(mapping = aes(x = strain, y = Cun_avg_cPBP.mg.day.L), fill = columnGrey) +
  geom_errorbar(mapping = aes(x = strain, ymin = Cun_avg_cPBP.mg.day.L - Cun_sd_cPBP.mg.day.L, ymax = Cun_avg_cPBP.mg.day.L + Cun_sd_cPBP.mg.day.L), color = "black", width = 0.2) +
  geom_text(aes(x = strain, y = Cun_avg_cPBP.mg.day.L + Cun_sd_cPBP.mg.day.L + 0.003, label = mclMGDL$Letters)) +
  scale_y_continuous(expand = expansion(mult = c(0, .1))) + 
  labs(y = "mg L⁻¹ day⁻¹", x = "")
ggsave("./plots/cPBP_mg.L.day.tiff")

# plot of PC concentration as mg/g DW
ggplot(data = allDataSmr) +
  geom_col(mapping = aes(x = strain, y = Cun_avg_cPBP_mg.g), fill = columnGrey) +
  geom_errorbar(mapping = aes(x = strain, ymin = Cun_avg_cPBP_mg.g - Cun_sd_cPBP_mg.g, ymax = Cun_avg_cPBP_mg.g + Cun_sd_cPBP_mg.g), color = "black", width = 0.2) +
  geom_text(aes(x = strain, y = Cun_avg_cPBP_mg.g + Cun_sd_cPBP_mg.g + 0.5, label = mclMGG$Letters)) +
  scale_y_continuous(expand = expansion(mult = c(0, .1))) + 
  labs(y = "mg g⁻¹", x = "")
ggsave("./plots/cPBP_mg.g.tiff")

# plot of PC concentrations as pg / cell
ggplot(data = allDataSmr) +
  geom_col(mapping = aes(x = strain, y = Cun_avg_cPBP_pg.cell), fill = columnGrey) +
  geom_errorbar(mapping = aes(x = strain, ymin = Cun_avg_cPBP_pg.cell - Cun_sd_cPBP_pg.cell, ymax = Cun_avg_cPBP_pg.cell + Cun_sd_cPBP_pg.cell), color = "black", width = 0.2) +
  geom_text(aes(x = strain, y = Cun_avg_cPBP_pg.cell + Cun_sd_cPBP_pg.cell + 6, label = mclPGCELL$Letters)) +
  scale_y_continuous(expand = expansion(mult = c(0, .1))) + 
  labs(y = "pg cell⁻¹", x = "")
ggsave("./plots/cPBP_pg.cell.tiff")

# plot cell concentrations at end
ggplot(data = allDataSmr) +
   geom_col(mapping = aes(x = strain, y = avgCells.mL), fill = columnGrey) +
   geom_errorbar(mapping = aes(x = strain, ymin = avgCells.mL - sdCells.mL, ymax = avgCells.mL + sdCells.mL), color = "black", width = 0.2) +
   scale_y_continuous(expand = expansion(mult = c(0, .1))) + 
   labs(y = "cells mL⁻¹", x = "")
 ggsave("./plots/END-avgCells.mL.tiff")

##### FIND PEAKS and plot spectra #####
#go through spectra files and plot each one with peaks
for (i in seq_along(files)) {
  #strain and replicate info from first row
  name <- (read_lines(files[i], n_max = 1))
  name <- (str_sub(name, 2, -2)) #remove semicolons from start and end

  #absorbance data
  spectrum <- read_csv2(files[i], na = "", skip = 2, col_types = "dd_", col_names = c("Wavelength", "Absorbance"))

  #plot
  ggplot(data = spectrum) +
  geom_path(mapping = aes(x = Wavelength, y = Absorbance)) +
  stat_peaks(mapping = aes(x = Wavelength, y = Absorbance), geom = "point", colour = "red", ignore_threshold = 0.1, span = 501) +
  stat_peaks(mapping = aes(x = Wavelength, y = Absorbance), geom = "text", x.label.fmt = "%s",ignore_threshold = 0.1, span = 501, angle = 66, hjust = -0.1)
  ggsave(filename = paste(paste("./plots/spectra", name, sep ="/"), "tiff", sep = "."))
}
