# STS3409 GA2: Statistical Inference and Anomaly Detection in Java Climate Data

Interactive ShinyR dashboard for hypothesis testing, generalised linear models and outlier detection on daily
climate data for **Java, Indonesia, 1964-2014**. STS3409 Computational Statistics, Group Assignment 2.
It extends our GA1 maximum likelihood dashboard.

- **Live app:** [add GA2 link after deployment]
- **Report and slides:** [add links]

## Features
| Tab | What it does |
|---|---|
| Tabs 1-4 (from GA1) | Data exploration, MLE fitting, likelihood surfaces and goodness-of-fit |
| 5. Tests & ANOVA | Compare seasons, decades or ENSO phases: ANOVA, Welch, Kruskal-Wallis, Tukey, assumption checks |
| 6. GLM | Gamma or Gaussian models for monthly means; Poisson or Negative Binomial for extreme-day counts; diagnostics and Cook's distance |
| 7. Outliers | Mahalanobis, Z-score, modified Z and IQR; timeline, drag-to-select scatterplot, boxplot, CSV download |

## Data
NASA GLDAS Catchment Land Surface Model L4 daily 0.25 degree V2.0 (GES DISC, Giovanni area-averaged series),
box 106E-114E, 8S-6S. 18,627 daily values for each variable:

| Column | Variable | Unit |
|---|---|---|
| `sw_rad_wm2` | Shortwave radiation | W/m2 |
| `evap_mm_day` | Evapotranspiration | mm/day |
| `qair_g_kg` | Specific humidity | g/kg |

See `data/data_dictionary.md`. Raw files are in `data/raw/`. To rebuild the cleaned data, run
`source("scripts/clean_data_java.R")` from the project folder.

## Run locally
1. Install R 4.1 or later, then the packages:
   ```r
   install.packages(c("shiny", "bslib", "plotly", "DT", "ggplot2", "MASS"))
   ```
2. Set the working directory to the folder containing `ui.R` and run:
   ```r
   shiny::runApp()
   ```

## Method notes
- Tests use one mean per year (and season) to reduce daily autocorrelation.
- Outlier scores are calculated within each calendar month, so the monsoon cycle is not flagged.
- The default IQR threshold in the app is 3; set it to 1.5 to reproduce the report.
- Monthly GLM residuals are autocorrelated, so standard errors may be too small.

## Build the report
In `latex/`, run `pdflatex report.tex` twice, or upload the folder to Overleaf.

## Reproducibility
`DESCRIPTION` lists the packages. To create the lockfile, run `renv::init()` and `renv::snapshot()`,
then commit `renv.lock`.

## Project layout
| Path | Purpose |
|---|---|
| `global.R`, `ui.R`, `server.R` | App entry points |
| `R/mod_ga2.R` | GA2 tabs: tests, GLM, outliers |
| `R/helpers.R`, `R/mle_*.R` | Shared functions and MLE (GA1) |
| `R/mod_eda_diag1.R`, `R/mod_eda_diag2.R` | Exploration and diagnostics (GA1) |
| `data/`, `scripts/` | Data and cleaning script |
| `latex/` | GA2 report source and figures |
| `deploy.R` | Deployment to shinyapps.io |

## Team
| Member | GA2 responsibility |
|---|---|
| Member 1: [name] | Outliers, final app, GitHub, deployment |
| Member 2: [name] | Tests & ANOVA, final report |
| Member 3: [name] | GLM, final slides |
