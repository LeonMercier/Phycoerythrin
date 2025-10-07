library(dplyr)
library(readr)
library(forcats)
library(tibble)
library(ggplot2)
library(knitr) # for kable()
library(car) # for leveneTest()
library(multcompView) # for multCompLetters()
library(gridExtra) # for visualising regression lines with grid.arrange()

##### DATA IMPORT AND CLEANUP #####

# fill=TRUE handles missing values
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

# NATURAL log transformation
cellData <- mutate(cellData, logRealCellsMuL = log(realCells_muL))

#remove observations that are either before or after exponential phase
regrData <- filter(cellData, 
                      (strain == "C. curvata"                     & day <= 7) |
                      (strain == "C. erosa"                       & day <= 11 & day > 0 ) |
                      (strain == "C. lundii"                      & day <= 11) |
                      (strain == "C. marssonii"                   & day <= 11) |
                      (strain == "C. ozolinii"                    & day <= 7) |
                      (strain == "C. pyrenoidifera (CCAP 979/61)" & day < 14 & day >= 0) |
                      (strain == "C. pyrenoidifera (NIVA 2/81)"   & day <= 7) |
                      (strain == "C. sp. CPCC 336"                & day <= 14 & day > 0 ) |
                      (strain == "P. sulcata"                     & day <= 10) |
                      (strain == "R. salina"                      & day <= 10) 
                   )
regrData <- droplevels(regrData)

##### ANALYSIS #####

# Allocate a new data frame for the regressions
regResult <- filter(cellData, replicate != "ymppi" & day < 5)
regResult <- ungroup(regResult)
regResult <- select(regResult, strain, replicate)
regResult <- mutate(regResult, r.sq = 0.0, r.sq.adj = 0.0, slope = 0.0, intercept = 0.0)

# fit regressions and write data to a new DF
plots <- list()
i_plot <- 1
for(s in levels(regrData$strain)) { # for each strain
  for(r in c("A", "B", "C")) { # and each replicate of each strain
    lm <- lm(logRealCellsMuL ~ day, data = filter(regrData, strain == s & replicate %in% c("ymppi", r)))
    regResult[regResult$strain == s & regResult$replicate == r, "r.sq"]      <- summary(lm)$r.squared
    regResult[regResult$strain == s & regResult$replicate == r, "r.sq.adj"]  <- summary(lm)$adj.r.squared
    regResult[regResult$strain == s & regResult$replicate == r, "slope"]     <- lm$coefficients[["day"]]
    regResult[regResult$strain == s & regResult$replicate == r, "intercept"] <- lm$coefficients[["(Intercept)"]]
    regResult[regResult$strain == s & regResult$replicate == r, "p"] <- anova(lm)[["Pr(>F)"]][1]
    
    # the remainder of the loop is only for plotting regression lines
    data <- filter(regrData, replicate == r | replicate == "ymppi", strain == s)
    lbl <- paste(paste("R²=", sprintf("%.3f", round(summary(lm)$adj.r.squared, digits = 3))), 
                 paste("Slope=", sprintf("%.3f", round(lm$coefficients[["day"]], digits = 3))), sep = "\n")
    p <- ggplot(data, aes(day, logRealCellsMuL)) +
      geom_point() +
      geom_abline(slope = lm$coefficients[['day']], intercept = lm$coefficients[['(Intercept)']]) +
      annotate(geom = "text", size = 3, label = lbl, x = min(data$day) + max(data$day)*0.3, y = max(data$logRealCellsMuL)- max(data$logRealCellsMuL)*0.1 ) +
      labs(x = NULL, y = NULL, title = paste(s, r, sep = " ")) +
      theme(plot.title = element_text(size = 10))
    plots[[i_plot]] <- p
    i_plot <- i_plot +1
  }
}
# uncomment the below line to see the individual regression lines (can be slow)
#grid.arrange(grobs = plots, ncol = 6)

regResult <- group_by(regResult, strain)
regResSmr <- summarise(regResult,
                       avg_r.sq = mean(r.sq), sd_r.sq = sd(r.sq),
                       avg_r.sq.adj = mean(r.sq.adj), sd_r.sq.adj = sd(r.sq.adj),
                       avg_slope = mean(slope), sd_slope = sd(slope),
                       avg_intercept = mean(intercept), sd_intercept = sd(intercept))



# Test assumption of equal variances
print(leveneTest(slope ~ strain, data = regResult)) # high p-value => no evidence of differing variances
# Fit ANOVA and inspect it
aov <- aov(slope ~ strain, data = regResult)
print(summary(aov))
par(mfrow = c(1,2))
plot(aov, c(1,2))
# Calculate pairwise differences
tukey <- TukeyHSD(aov)
# Compute labels based on pairwise differences and turn the named list into a data frame
mcl <- as.data.frame(multcompLetters(tukey[[1]][,4])["Letters"]) %>% rownames_to_column()

#combine results with labels of pairwise comparisons
regResSmr <- inner_join(regResSmr, mcl, by = c("strain" = "rowname"))

# print table of results
print(kable(select(regResSmr, strain, avg_slope, sd_slope, Letters, avg_r.sq), format.args = list(digits = 3)))

      
