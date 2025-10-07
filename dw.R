library(dplyr)
library(readr)
library(forcats)
library(tibble)
library(ggplot2)
library(car) # for leveneTest()
library(multcompView) # for multCompLetters()

##### DATA IMPORT AND CLEANUP #####
# Header reads first row as variable names, dec defines decimal separator so numeric values are detected correctly
dwData <- read.table("dw.csv", header = TRUE, dec = ",", sep = ";")

# Factorize strain column and change strain names for clarity. C. ovata has been reclassified as C. pyrenoidifera
dwData <- mutate(dwData, strain = fct_recode(strain,
                                             "R. sp. 0194" = "194",
                                             "C. pyrenoidifera\n(CCAP 979/61)" = "C. ovata",
                                             "C. pyrenoidifera\n(NIVA 2/81)" = "C. pyrenoidifera",
                                             "R. salina" = "757",
                                             "P. sulcata" = "PS",
                                             "C. mesostigmatica" = "CM",
                                             "C. sp. CPCC 336" = "CPCC 336",
                                             "C. sp. K-1876" = "K1876"))
# Removing strains where we have no phycoerythrin data. C. sp. K-1876 and R. sp. 0194 grew so poorly that PBP content could not be measured. C. mesostigmatica is a phycocyanin producer.
dwData <- filter(dwData, !strain %in% c("C. sp. K-1876", "R. sp. 0194", "C. mesostigmatica"))

# Alphabetic order
dwData$strain <- factor(dwData$strain, levels = sort(levels(dwData$strain)))

# Tidyverse verbs used on a grouped dataframe automatically act on the groups
dwData <- group_by(dwData, strain)

# Calculate yield in g/L/d
dwData <- mutate(dwData, gLd = gL/duration)

# Calculate averages and standard deviations
dwSmr <- summarise(dwData, avgDW = mean(gL), sdDW = sd(gL), avggLd = mean(gLd), sdgLd = sd(gLd))

# Set theme for subsequent plots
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
# Bar colour for plots
columnGrey <- "grey60"

##### MAIN ANALYSIS #####
### g/L #####
# Test assumption of equal variances
print(leveneTest(gL ~ strain, data = dwData)) # high p-value => no evidence of differing variances
# Fit ANOVA and inspect it
aov_g.L <- aov(gL ~ strain, data = dwData)
print(summary(aov_g.L))
par(mfrow = c(1,2))
plot(aov_g.L, c(1,2))
# Calculate pairwise differences
tukey_g.L <- TukeyHSD(aov_g.L)
# Compute labels based on pairwise differences and turn the named list into a data frame so that we can use arrange to alphabeticize it
mcl <- as.data.frame(multcompLetters(tukey_g.L[[1]][,4])["Letters"]) %>% rownames_to_column() %>% arrange(rowname)

# Plot
p <- ggplot(data = dwSmr) 
p <- p + geom_col(mapping = aes(x = strain, y = avgDW), fill = columnGrey)
p <- p + geom_errorbar(mapping = aes(x = strain, ymin = avgDW - sdDW, ymax = avgDW + sdDW), color = "black", width = 0.2)
p <- p + scale_y_continuous(expand = expansion(mult = c(0, .1)))  #eliminates space between bars and bottom axis
p <- p + geom_text(aes(x = strain, y = avgDW + sdDW + 0.02, label = mcl$Letters)) # Apply labels
p <- p + labs(y = "g L⁻¹", x = "")
ggsave("plots/dw.tiff", p)

### g/L/d #####
# Test assumption of equal variances
print(leveneTest(gLd ~ strain, data = dwData)) # high p-value => no evidence of differing variances
# Fit ANOVA and inspect it
aov_g.L.d <- aov(gLd ~ strain, data = dwData)
print(summary(aov_g.L.d))
par(mfrow = c(1,2))
plot(aov_g.L.d, c(1,2))
# Calculate pairwise differences
tukey_g.L.d <- TukeyHSD(aov_g.L.d)
# Compute labels based on pairwise differences and turn the named list into a data frame so that we can use arrange to alphabeticize it
mcl <- as.data.frame(multcompLetters(tukey_g.L.d[[1]][,4])["Letters"]) %>% rownames_to_column() %>% arrange(rowname)

# Plot
p <- ggplot(data = dwSmr)
p <- p + geom_col(mapping = aes(x = strain, y = avggLd), fill = columnGrey)
p <- p + geom_errorbar(mapping = aes(x = strain, ymin = avggLd - sdgLd, ymax = avggLd + sdgLd), color = "black", width = 0.2)
p <- p + scale_y_continuous(expand = expansion(mult = c(0, .1)))  #eliminates space between bars and bottom axis
p <- p + geom_text(aes(x = strain, y = avggLd + sdgLd + 0.002, label = mcl$Letters)) # Apply labels
p <- p + labs(y = "g L⁻¹ d⁻¹", x = "")
ggsave("plots/dw-perday.tiff", p)
