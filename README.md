The code in this repository was used to do data analysis and generate plots for the article [Comparative analysis of phycoerythrin production in cryptophytes](https://doi.org/10.1007/s10811-021-02657-z) in the Journal of Applied Phycology

## Code

The .R files contain the code for processing the data. Plots will be placed in the empty "plots" directory. The code has been created with R version 4.0.3. The scripts load the required libraries but the following CRAN packages are needed: car, dplyr, forcats, ggplot2, ggpmisc, knitr, multcompView, readr, stringr, tibble.

## Data files

dw.csv contains the columns

- strain: note that C. ovata has been renamed to C. pyrenoidifera CCAP 979/61
- replicate
- gL: the measured dry weight in g L-1
- duration: duration in days from inoculation to harvest and DW measurement

cellCounts.csv contains the columns

- day: day of sampling, 0 being the day of inoculation
- PVM: date
- strain: note that C. ovata has been renamed to C. pyrenoidifera CCAP 979/61
- replicate: "ymppi" signifies that the sample was taken from the culture used for inoculating the experimental cultures. A further dilution for inoculation is taken into account in the R scripts.
- dilution factor: how much the sample was diluted before counting
- squares counted: how many squares were counted on the Sedgewick Rafter counting chamber
- total cells counted: the sum of cells observed in all the counted squares

The spectra folder contains a file for each replicate of each strain. The first line of the files contains the sample code. Then follow the column names and data:
Wavelength [nm]: the wavelength in nm
Absorbance: the absorbance, no dilution of samples was necessary
