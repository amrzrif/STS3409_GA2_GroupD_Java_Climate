# ==============================================================================
# R/mod_eda_diag1.R
# Shiny Modules for:
#   1) Tab 1: Data Explorer (mod_eda_ui / mod_eda_server)
#   2) Tab 4 (Part 1): Density Overlay & ECDF Diagnostics (mod_diag1_ui / mod_diag1_server)
#
# Author: Qiu Tianshuo (Member 1)
# Required Packages: shiny, ggplot2, plotly
# ==============================================================================

library(shiny)
library(ggplot2)
library(plotly)

java_var_choices <- c(
  "Specific Humidity (g/kg)"    = "qair_g_kg",
  "Evapotranspiration (mm/day)" = "evap_mm_day",
  "Shortwave Radiation (W/m^2)" = "sw_rad_wm2"
)

java_var_labels <- setNames(names(java_var_choices), unname(java_var_choices))

java_season_levels <- c(
  "Wet Season (NW Monsoon)",
  "Transition",
  "Dry Season (SE Monsoon)"
)

java_season_colors <- c(
  "Wet Season (NW Monsoon)" = "#1f78b4",
  "Transition"              = "#7f7f7f",
  "Dry Season (SE Monsoon)" = "#e66101"
)

calc_skewness <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 3 || sd(v) == 0) return(NA)
  mean(((v - mean(v)) / sd(v))^3)
}

get_dist_funs <- function(dist_name, params) {
  d <- tolower(dist_name)
  p <- unname(unlist(params))
  p_names <- tolower(names(params))

  if (d == "normal") {
    mu    <- p[1]
    sigma <- p[2]
    list(
      label = sprintf("Normal (mu = %.4f, sigma = %.4f)", mu, sigma),
      pdf   = function(z) dnorm(z, mean = mu, sd = sigma),
      cdf   = function(z) pnorm(z, mean = mu, sd = sigma)
    )
  } else if (d == "gamma") {
    shape <- p[1]
    if ("scale" %in% p_names) {
      scale <- p[2]
      list(
        label = sprintf("Gamma (shape = %.4f, scale = %.4f)", shape, scale),
        pdf   = function(z) dgamma(z, shape = shape, scale = scale),
        cdf   = function(z) pgamma(z, shape = shape, scale = scale)
      )
    } else {
      rate <- p[2]
      list(
        label = sprintf("Gamma (shape = %.4f, rate = %.4f)", shape, rate),
        pdf   = function(z) dgamma(z, shape = shape, rate = rate),
        cdf   = function(z) pgamma(z, shape = shape, rate = rate)
      )
    }
  } else if (d == "weibull") {
    shape <- p[1]
    scale <- p[2]
    list(
      label = sprintf("Weibull (shape = %.4f, scale = %.4f)", shape, scale),
      pdf   = function(z) dweibull(z, shape = shape, scale = scale),
      cdf   = function(z) pweibull(z, shape = shape, scale = scale)
    )
  } else {
    stop(paste("Unsupported distribution:", dist_name))
  }
}

# ==============================================================================
# MODULE 1: TAB 1 - DATA EXPLORER (EDA)
# ==============================================================================

mod_eda_ui <- function(id) {
  ns <- NS(id)

  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Data Explorer Controls"),
      selectInput(
        inputId  = ns("var"),
        label    = "Climate Variable:",
        choices  = java_var_choices,
        selected = "qair_g_kg"
      ),
      sliderInput(
        inputId = ns("year_range"),
        label   = "Year Range:",
        min     = 1964,
        max     = 2014,
        value   = c(1964, 2014),
        step    = 1,
        sep     = ""
      ),
      checkboxGroupInput(
        inputId  = ns("seasons"),
        label    = "Monsoon Seasons:",
        choices  = java_season_levels,
        selected = java_season_levels
      ),
      radioButtons(
        inputId  = ns("ts_freq"),
        label    = "Time-Series Resolution:",
        choices  = c("Monthly Mean (Fast)" = "monthly", "Daily Raw" = "daily"),
        selected = "monthly"
      ),
      sliderInput(
        inputId = ns("bins"),
        label   = "Histogram Bins:",
        min     = 15,
        max     = 60,
        value   = 35,
        step    = 5
      ),
      helpText("Dataset: NASA GLDAS v2.0 daily climate data for Java Island (1964-2014).")
    ),
    mainPanel(
      width = 9,
      h4("Descriptive Statistics (Overall & By Monsoon Season)"),
      tableOutput(ns("summary_table")),
      hr(),
      h4("Temporal Evolution"),
      plotlyOutput(ns("ts_plot"), height = "370px"),
      br(),
      fluidRow(
        column(
          width = 6,
          h4("Empirical Distribution"),
          plotlyOutput(ns("hist_plot"), height = "320px")
        ),
        column(
          width = 6,
          h4("Seasonal Comparison"),
          plotlyOutput(ns("box_plot"), height = "320px")
        )
      )
    )
  )
}

mod_eda_server <- function(id, data) {
  moduleServer(id, function(input, output, session) {

    base_data <- reactive({
      df <- if (is.reactive(data)) data() else data
      req(is.data.frame(df))
      df$date   <- as.Date(df$date)
      df$season <- factor(df$season, levels = java_season_levels)
      df
    })

    filtered_df <- reactive({
      df <- base_data()
      validate(
        need(length(input$seasons) > 0, "Please select at least one monsoon season.")
      )
      keep <- df$year >= input$year_range[1] &
              df$year <= input$year_range[2] &
              as.character(df$season) %in% input$seasons
      sub_df <- df[keep, , drop = FALSE]
      validate(
        need(nrow(sub_df) > 0, "No observations match the selected filters.")
      )
      sub_df
    })

    var_label <- reactive({
      unname(java_var_labels[input$var])
    })

    output$summary_table <- renderTable({
      df    <- filtered_df()
      v_col <- input$var

      make_row <- function(label, v) {
        data.frame(
          Subset   = label,
          N        = length(v),
          Mean     = round(mean(v), 3),
          SD       = round(sd(v), 3),
          Median   = round(median(v), 3),
          Min      = round(min(v), 3),
          Max      = round(max(v), 3),
          Skewness = round(calc_skewness(v), 3),
          stringsAsFactors = FALSE
        )
      }

      rows <- list(make_row("Selected Overall", df[[v_col]]))
      for (s in java_season_levels) {
        if (s %in% input$seasons) {
          v_s <- df[[v_col]][as.character(df$season) == s]
          if (length(v_s) > 0) {
            rows[[length(rows) + 1]] <- make_row(s, v_s)
          }
        }
      }
      do.call(rbind, rows)
    }, striped = TRUE, hover = TRUE, bordered = TRUE, width = "100%")

        output$ts_plot <- renderPlotly({
      df <- filtered_df()
      plot_df <- data.frame(date = df$date, season = as.character(df$season), value = df[[input$var]])
      leg <- list(orientation = "h", x = 0.5, xanchor = "center", y = -0.25, yanchor = "top")

      if (input$ts_freq == "monthly") {
        plot_df$ym <- as.Date(paste0(format(plot_df$date, "%Y-%m"), "-15"))
        agg_df <- aggregate(value ~ ym + season, data = plot_df, FUN = mean)
        agg_df <- agg_df[order(agg_df$ym), ]
        pl <- plot_ly()
        if (length(input$seasons) == 3)
          pl <- add_lines(pl, data = agg_df, x = ~ym, y = ~value, name = "Monthly mean", showlegend = FALSE,
                          line = list(color = "rgba(99,99,99,0.55)", width = 1), hoverinfo = "skip")
        pl <- add_markers(pl, data = agg_df, x = ~ym, y = ~value, color = ~season, colors = java_season_colors,
                          marker = list(size = 5, opacity = 0.85))
        xl <- "Date (Monthly Mean)"
      } else {
        pl <- plot_ly(plot_df, x = ~date, y = ~value, color = ~season, colors = java_season_colors,
                      type = "scattergl", mode = "markers", marker = list(size = 3, opacity = 0.5))
        xl <- "Date (Daily)"
      }
      layout(pl, xaxis = list(title = xl), yaxis = list(title = var_label()), legend = leg,
             margin = list(t = 25, b = 95))
    })

    output$hist_plot <- renderPlotly({
      df <- filtered_df(); v <- df[[input$var]]
      plot_ly(x = v, type = "histogram", nbinsx = input$bins, name = "Days",
              marker = list(color = "#2c7fb8", line = list(color = "white", width = 1)), opacity = 0.85) |>
        layout(xaxis = list(title = var_label()), yaxis = list(title = "Frequency (Days)"),
               shapes = list(list(type = "line", x0 = mean(v), x1 = mean(v), y0 = 0, y1 = 1, yref = "paper",
                                  line = list(color = "#d95f02", dash = "dash", width = 2))),
               annotations = list(list(x = mean(v), y = 1, yref = "paper", text = "mean", showarrow = FALSE,
                                       xanchor = "left", font = list(color = "#d95f02"))),
               showlegend = FALSE)
    })

    output$box_plot <- renderPlotly({
      df <- filtered_df()
      plot_df <- data.frame(season = droplevels(df$season), value = df[[input$var]])
      plot_ly(plot_df, x = ~season, y = ~value, color = ~season, colors = java_season_colors,
              type = "box", marker = list(opacity = 0.25, size = 3)) |>
        layout(xaxis = list(title = "", tickangle = -12), yaxis = list(title = var_label()), showlegend = FALSE)
    })
  })
}
# ==============================================================================
# MODULE 2: TAB 4 (PART 1) - FITTED DENSITY OVERLAY & ECDF DIAGNOSTICS
# ==============================================================================

mod_diag1_ui <- function(id) {
  ns <- NS(id)

  tagList(
    fluidRow(
      column(
        width = 6,
        h4("Fitted Density Overlay"),
        plotlyOutput(ns("density_plot"), height = "410px")
      ),
      column(
        width = 6,
        h4("Empirical vs. Theoretical CDF (ECDF)"),
        plotlyOutput(ns("ecdf_plot"), height = "410px")
      )
    ),
    div(
      style = "margin-top: 8px; color: #555; font-size: 0.9em;",
      textOutput(ns("gof_caption"))
    )
  )
}

mod_diag1_server <- function(id,
                             x_reactive,
                             dist_reactive,
                             mle_res_reactive,
                             var_label_reactive = NULL) {
  moduleServer(id, function(input, output, session) {

    diag_data <- reactive({
      validate(
        need(
          !is.null(mle_res_reactive()) && !is.null(x_reactive()),
          "Run Maximum Likelihood Estimation in Tab 2 to view diagnostics."
        )
      )

      x <- na.omit(x_reactive())
      x <- x[is.finite(x)]
      res <- mle_res_reactive()
      dist_info <- get_dist_funs(dist_reactive(), res$params)

      ks_d <- unname(suppressWarnings(ks.test(x, dist_info$cdf)$statistic))

      x_lab <- "Observed Climate Value"
      if (!is.null(var_label_reactive)) {
        v <- if (is.reactive(var_label_reactive)) var_label_reactive() else var_label_reactive
        if (v %in% names(java_var_labels)) {
          x_lab <- unname(java_var_labels[v])
        } else {
          x_lab <- as.character(v)
        }
      }

      list(
        x         = x,
        x_sorted  = sort(x),
        n         = length(x),
        dist_info = dist_info,
        ks_d      = ks_d,
        x_lab     = x_lab
      )
    })

output$density_plot <- renderPlotly({
      b <- diag_data()
      n_bins <- max(12, min(45, round(sqrt(b$n) / 2)))
      grid_x <- seq(min(b$x), max(b$x), length.out = 300)
      kde_obj <- density(b$x, from = min(b$x), to = max(b$x), n = 300)

      plot_ly() |>
        add_histogram(x = b$x, histnorm = "probability density", nbinsx = n_bins, name = "Histogram",
                      marker = list(color = "rgba(166,206,227,0.75)", line = list(color = "white", width = 1))) |>
        add_lines(x = grid_x, y = b$dist_info$pdf(grid_x), name = "Fitted MLE PDF",
                  line = list(color = "#d7191c", width = 2.5)) |>
        add_lines(x = kde_obj$x, y = kde_obj$y, name = "Empirical KDE",
                  line = list(color = "#1f4e78", width = 2)) |>
        layout(title = list(text = b$dist_info$label, x = 0.5, xanchor = "center", font = list(size = 14)),
               xaxis = list(title = b$x_lab), yaxis = list(title = "Density"),
               legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.25, yanchor = "top"),
               margin = list(t = 55, b = 95))
    })

    output$ecdf_plot <- renderPlotly({
      b <- diag_data()
      idx   <- unique(round(seq(1, b$n, length.out = min(b$n, 500))))
      x_pts <- b$x_sorted[idx]

      plot_ly() |>
        add_lines(x = x_pts, y = idx / b$n, name = "Empirical CDF",
                  line = list(color = "#1f78b4", width = 2.5)) |>
        add_lines(x = x_pts, y = b$dist_info$cdf(x_pts), name = "Theoretical MLE CDF",
                  line = list(color = "#d7191c", width = 2, dash = "dash")) |>
        layout(title = list(text = sprintf("Max ECDF Deviation (K-S D) = %.4f", b$ks_d),
                            x = 0.5, xanchor = "center", font = list(size = 14)),
               xaxis = list(title = b$x_lab), yaxis = list(title = "Cumulative Probability F(x)"),
               legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.25, yanchor = "top"),
               margin = list(t = 55, b = 95))
    })

    output$gof_caption <- renderText({
      b <- diag_data()
      sprintf(
        "Diagnostics based on n = %s observations | %s | Max vertical ECDF discrepancy D = %.4f.",
        format(b$n, big.mark = ","),
        b$dist_info$label,
        b$ks_d
      )
    })
  })
}
