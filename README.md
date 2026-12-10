# Variables associated with infant mortality: a regression analysis

Final project for *Lenguajes Estadísticos*, Universidad Nacional de Colombia (2026).
Authors: Santiago Casas Moreno, Sergio Carrillo Cabrera and Danna Lesley Cruz Reyes. Original analysis code by Edwin Alvarez.

We model the infant mortality rate (IMR) of 237 countries and areas with demographic
indicators from the UN *World Population Prospects 2024* (medium variant). The main model is
a multiple linear regression for log(IMR) in 2019; its predictive performance is compared with
a random forest (`ranger`) and a persistence baseline in a conditional evaluation (models trained in
2000 or 2010 and applied to the predictors observed in 2019), and the model is contrasted with the UN
projections for 2024–2100.

## Repository structure

```
data/
  raw/WPP2024_Demographic_Indicators_Medium_csv.gz   original UN file (as distributed in the ASA DataQuest 2026 folder)
  raw/WPP2024_Demographic_Indicators_notes.csv       UN indicator codebook
  base_limpia.csv                                    clean dataset (output of R/01_data.R)
R/
  01_data.R     reading, cleaning, checks and data tables
  02_models.R   regression, random forest, prediction comparison, Moran's I, UN scenarios, figures
output/
  tables/       all tables (CSV), in English
  figures/      all figures (PDF and PNG), in English
  resultados.txt  every number reported in the article
```

## How to reproduce

From the repository root, in R (tested with R 4.3.3):

```r
install.packages(c("car", "sandwich", "lmtest", "ranger", "sf", "spdep",
                   "rnaturalearthdata", "ggplot2"))
source("R/01_data.R")    # writes data/base_limpia.csv and the data tables
source("R/02_models.R")  # writes the model tables, figures and output/resultados.txt
```

The random forest uses `set.seed(2026)`, so the results are reproducible.

## Clean dataset (`data/base_limpia.csv`)

One row per country and year, 1950–2100 (237 countries × 151 years = 35,787 rows), no missing values.

| Column | Description |
|---|---|
| `LocID`, `ISO3_code`, `Location` | UN location code, ISO3 code and name |
| `region` | Geographic region (Africa, Asia, Europe, Latin America and the Caribbean, Northern America, Oceania) |
| `Time`, `period` | Year; `Estimate` (1950–2023) or `Projection` (2024–2100) |
| `IMR`, `logIMR` | Infant mortality rate (infant deaths per 1,000 live births) and its natural log |
| `TFR` … `pctBirths1519` | The 15 candidate predictors (see `output/tables/tab_dictionary.csv` for descriptions and units) |

Derived variables: `logPop = log(TPopulation1July)`, `logDens = log(PopDensity)`,
`pctBirths1519 = 100 × Births1519 / Births`.

## Data source and license

United Nations, Department of Economic and Social Affairs, Population Division (2024).
*World Population Prospects 2024*, Demographic Indicators, medium variant. Licensed under CC BY 3.0 IGO.
