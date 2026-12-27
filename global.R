# global.R -- loaded once at app start (also by shinyapps.io)
options(shiny.autoload.r = FALSE) 
suppressPackageStartupMessages({ library(shiny); library(bslib); library(plotly); library(DT); library(ggplot2) })
`%||%` <- function(a, b) if (is.null(a)) b else a

# Order matters: helpers -> distribution fitters -> Shiny modules
for (f in c("helpers", "mle_normal", "mle_gamma", "mle_weibull",
            "mle_engine", "mod_eda_diag1", "mod_eda_diag2",
            "glm_engine", "mod_glm", "mod_ga2"))
  source(file.path("R", paste0(f, ".R")), local = FALSE, encoding = "UTF-8")

dat0 <- read.csv("data/indonesia_java_climate_1964_2014.csv", stringsAsFactors = FALSE)
dat0$date <- as.Date(dat0$date)
