step_card <- function(n, title, text, btn_id, btn_label) {
  div(class = "col-sm-3 d-flex mb-3",
    div(class = "step-card w-100",
      div(class = "step-circle", n), h5(title), p(text),
      actionButton(btn_id, btn_label, class = "btn-outline-primary btn-sm")))
}

kpi_card <- function(value, label, icon_name) {
  div(class = "kpi-card",
      div(class = "kpi-icon", icon(icon_name)),
      div(class = "kpi-value", value),
      div(class = "kpi-label", label))
}

navbarPage(
  title = "Java Climate Lab",
  theme = bs_theme(version = 5, bootswatch = "flatly", primary = "#0b3d6e", "font-size-base" = "0.95rem"),
  id = "tabs", collapsible = TRUE,
  header = tags$head(tags$style(HTML("
    .navbar-brand{font-weight:700}
    .guide-box{background:#f4f8fc;border:1px solid #cfe0f1;border-left:4px solid #0b3d6e;border-radius:6px;padding:.5rem .9rem;margin-bottom:1rem}
    .guide-box summary{cursor:pointer;font-weight:600;color:#0b3d6e}
    .guide-body{margin-top:.5rem;font-size:.92rem}
    .why-box{background:#fffbea;border:1px solid #f0e0a0;border-radius:6px;padding:.6rem .9rem;margin-bottom:1rem;font-size:.92rem}
    .step-h{margin-top:1rem;font-weight:600;color:#0b3d6e}
    .step-n,.step-circle{display:inline-flex;align-items:center;justify-content:center;background:#0b3d6e;color:#fff;border-radius:50%;font-weight:700}
    .step-n{width:1.5rem;height:1.5rem;margin-right:.45rem;font-size:.85rem}
    .step-card{border:1px solid #dde4ec;border-radius:10px;padding:1rem;background:#fff;text-align:center;display:flex;flex-direction:column;align-items:center}
    .step-card p{flex-grow:1}
    .step-circle{width:2.4rem;height:2.4rem;font-size:1.1rem;margin-bottom:.5rem}
    .alert{margin-bottom:.8rem} table{font-size:.9rem} .card-header{background:#f4f8fc}
    .well{background:#fafcfe}
    .kpi-row{display:flex;flex-wrap:wrap;gap:.8rem;margin:1rem 0 1.4rem}
    .kpi-card{flex:1 1 160px;background:#fff;border:1px solid #dde4ec;border-top:4px solid #0b3d6e;border-radius:10px;padding:.9rem;text-align:center}
    .kpi-icon{color:#0b3d6e;font-size:1.3rem}
    .kpi-value{font-size:1.6rem;font-weight:700;color:#0b3d6e}
    .kpi-label{font-size:.82rem;color:#5a6b7b}")),
                     withMathJax()),
  
  # ------------------------------------------------------------------ Home
  tabPanel("Home", icon = icon("house"),
           fluidRow(column(10, offset = 1,
                           h2("Interactive Maximum Likelihood Estimation for Java Climate Indicators"),
                           p(class = "lead", "Explore 51 years of daily NASA climate data for Java, Indonesia, fit statistical distributions by maximum ",
                             "likelihood, and see how certain each estimate is."),
                           div(class = "kpi-row",
                               kpi_card(length(unique(dat0$year)), paste0("Years of data (", min(dat0$year), "\u2013", max(dat0$year), ")"), "calendar-days"),
                               kpi_card(format(nrow(dat0), big.mark = ","), "Daily records per variable", "database"),
                               kpi_card(sprintf("%.2f", mean(dat0$qair_g_kg)), "Mean specific humidity (g/kg)", "droplet"),
                               kpi_card(sprintf("%.2f", mean(dat0$evap_mm_day)), "Mean evapotranspiration (mm/day)", "leaf"),
                               kpi_card(sprintf("%.1f", mean(dat0$sw_rad_wm2)), "Mean shortwave radiation (W/m\u00b2)", "sun")),
                           h4("Follow the four steps"),
                           fluidRow(
                             step_card("1", "Explore", "Look at the raw data: time series, histograms and monsoon seasons.", "go_eda", "Open Tab 1"),
                             step_card("2", "Fit", "Choose a variable, a data subset and a distribution, then press Run MLE.", "go_fit", "Open Tab 2"),
                             step_card("3", "Visualise", "See the log-likelihood as a map, a 3-D hill and profile curves.", "go_surf", "Open Tab 3"),
                             step_card("4", "Check", "Confirm the fit with Q-Q plots, residuals, Fisher information and confidence intervals.", "go_diag", "Open Tab 4")),
                           br(),
                           div(class = "alert alert-success", icon("rocket"), strong(" Quick start: "),
                               "go to Tab 2 and press ", strong("Run MLE"), " with the default settings (humidity, one monsoon season, Normal). ",
                               "Then open Tabs 3 and 4 to see the surfaces and diagnostics for that same fit."),
                           div(class = "alert alert-warning", icon("triangle-exclamation"), strong(" Why not just fit all the daily data? "),
                               "Daily climate data are seasonal and each day resembles the previous one, which breaks the independence (i.i.d.) assumption behind standard MLE inference. ",
                               "The app therefore defaults to a single monsoon season and also offers annual maxima/minima (one value per year). ",
                               "Choosing \"All daily data\" is possible, but only to show how misleading the result can be."),
                           fluidRow(
                             column(6, card_box("The data",
                                                tags$ul(class = "mb-0",
                                                        tags$li(strong("Source: "), "NASA GLDAS Catchment Land Surface Model L4, daily, 0.25\u00b0 (GES DISC, via Giovanni)."),
                                                        tags$li(strong("Area: "), "Java Island, Indonesia (106\u00b0E\u2013114.3\u00b0E, 8.8\u00b0S\u20136\u00b0S), area-averaged."),
                                                        tags$li(strong("Period: "), "1 Jan 1964 \u2013 30 Dec 2014 (51 years, 18,627 days per variable)."),
                                                        tags$li(strong("Variables: "), "specific humidity (g/kg), evapotranspiration (mm/day), shortwave radiation (W/m\u00b2)."),
                                                        tags$li(strong("Seasons: "), "Wet = Nov\u2013Mar, Dry = May\u2013Sep, Transition = Apr and Oct.")))),
                             column(6, card_box("Glossary in plain words",
                                                tags$dl(class = "mb-0",
                                                        tags$dt("MLE"), tags$dd("The parameter values that make the observed data most probable."),
                                                        tags$dt("Log-likelihood"), tags$dd("A score of how well a set of parameters explains the data; higher is better."),
                                                        tags$dt("Score function"), tags$dd("The slope of the log-likelihood; it is zero at the maximum."),
                                                        tags$dt("Fisher information"), tags$dd("How sharply peaked the likelihood is; sharper means more precise."),
                                                        tags$dt("Wald vs profile CI"), tags$dd("A symmetric approximation versus the more accurate interval from the likelihood itself.")))))
           ))),
  
  # ------------------------------------------------------------- Tabs 1-4
  tabPanel("1. Explore Data", icon = icon("chart-line"),
           guide_box("How to use this tab",
                     tags$ul(tags$li("Pick a variable and narrow the years or seasons on the left; every plot and table updates."),
                             tags$li(strong("Time series"), " shows change over time (use Monthly Mean for speed); ", strong("Histogram"), " shows the shape you will later fit; ",
                                     strong("Box plots"), " compare monsoon seasons."),
                             tags$li("Skewness in the table hints at which distribution fits: near 0 = symmetric (Normal); positive = right-skewed (Gamma, or Weibull with small shape); negative = left-skewed (Weibull with shape above about 3.6). Radiation here is right-skewed, so a Weibull fits it poorly."))),
           mod_eda_ui("eda")),
  tabPanel("2. Fit Model (MLE)", icon = icon("gears"), mod_mle_engine_ui("mle", "engine")),
  tabPanel("3. Likelihood Surfaces", icon = icon("mountain"), mod_surface_diag2_ui("surf", "surface")),
  tabPanel("4. Check & Interpret", icon = icon("stethoscope"),
           guide_box("How to use this tab", p(class = "mb-0",
                                              "All results here belong to the latest fit from Tab 2. Work through the three sections left to right: ",
                                              strong("Fit vs data"), " (does the curve match?), ", strong("Fisher information & CIs"), " (how precise?), ",
                                              strong("Q-Q & residuals"), " (formal diagnostics).")),
           tabsetPanel(type = "pills",
                       tabPanel("Fit vs data", br(), mod_diag1_ui("diag1")),
                       tabPanel("Fisher information & CIs", br(), mod_mle_engine_ui("mle", "summary")),
                       tabPanel("Q-Q & residuals", br(), mod_surface_diag2_ui("surf", "diag")))),
  ga2_tabs[[1]], ga2_tabs[[2]], ga2_tabs[[3]]
)
