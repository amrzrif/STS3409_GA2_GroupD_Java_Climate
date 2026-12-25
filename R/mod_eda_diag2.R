# =============================================================================
# R/mod_surface_diag2.R
#   Tab 3        : likelihood surfaces (2-D contour, 3-D surface, profile curves)
#   Tab 4 Part 2 : Q-Q / P-P plots, residual diagnostics, goodness-of-fit table
# Author : Amir (Member 3)
# UI  : mod_surface_diag2_ui("surf", part = "surface")   # Tab 3
#       mod_surface_diag2_ui("surf", part = "diag")      # Tab 4
#     fit(), series() [date, x], dist(), var_label(), subset_label(), fit_fn()
# =============================================================================

.fmt <- function(v, d = 4) formatC(v, digits = d, format = "g")
.theme_p <- function(p) layout(p, font = list(size = 12), margin = list(t = 50))

mod_surface_diag2_server <- function(id, eng) {
  moduleServer(id, function(input, output, session) {
    fit  <- eng$fit
    meta <- reactive(attr(fit(), "meta"))
    
    banner <- renderUI({
      m <- meta()
      div(class = "alert alert-info py-2 small",
          strong("Current fit"), br(), m$dist, " \u2013 ", eng$var_label(), br(),
          eng$subset_label(), br(), "n = ", format(m$n, big.mark = ","))
    })
    output$banner_s <- banner; output$banner_d <- banner
    
    # ------------------------------------------------------------------ Tab 3
    grid <- reactive({
      f <- fit(); m <- meta(); p <- f$params; se <- f$se; r <- input$range_se
      rng <- function(i) {
        lo <- p[[i]] - r * se[[i]]
        if (is.finite(m$lb[i])) lo <- max(lo, m$lb[i] + 1e-6 * abs(p[[i]]))
        seq(lo, p[[i]] + r * se[[i]], length.out = input$grid_n)
      }
      a <- rng(1); b <- rng(2)
      z <- outer(a, b, Vectorize(function(u, v) f$ll_func(u, v)))   # rows: param1, cols: param2
      z[!is.finite(z)] <- NA
      list(a = a, b = b, z = z, rel = z - f$loglik)
    })
    
    output$contour <- renderPlotly({
      f <- fit(); m <- meta(); g <- grid(); p <- f$params; nm <- m$par_labels
      zr <- pmax(g$rel, -0.5 * qchisq(0.9999, 2))
      pl <- plot_ly() |>
        add_contour(x = g$a, y = g$b, z = t(zr), colorscale = "Viridis", showscale = TRUE,
                    contours = list(coloring = "fill", showlines = FALSE), ncontours = 25,
                    colorbar = list(title = "\u2113 \u2212 \u2113\u0302"), name = "rel. log-lik",
                    hovertemplate = "%{x:.4g}, %{y:.4g}<br>\u2113\u2212\u2113\u0302 = %{z:.2f}<extra></extra>")
      ov <- input$overlays
      if ("lik" %in% ov) {
        lv <- c(`50%` = .5, `90%` = .9, `95%` = .95, `99%` = .99)
        cols <- c("#ffffff", "#fde725", "#ff7f0e", "#d62728")
        for (j in seq_along(lv)) {
          cl <- contourLines(g$a, g$b, g$rel, levels = -0.5 * qchisq(lv[[j]], 2))
          for (k in seq_along(cl))
            pl <- pl |> add_paths(x = cl[[k]]$x, y = cl[[k]]$y, name = paste(names(lv)[j], "region"),
                                  legendgroup = names(lv)[j], showlegend = (k == 1),
                                  line = list(color = cols[j], width = 2))
        }
      }
      if ("wald" %in% ov) {
        R <- chol(m$vcov); t <- seq(0, 2 * pi, length.out = 200)
        e <- sqrt(qchisq(0.95, 2)) * t(R) %*% rbind(cos(t), sin(t))
        pl <- pl |> add_paths(x = p[[1]] + e[1, ], y = p[[2]] + e[2, ], name = "95% Wald ellipse",
                              line = list(color = "#00e5ff", dash = "dash", width = 2))
      }
      if ("mle" %in% ov)
        pl <- pl |> add_markers(x = p[[1]], y = p[[2]], name = "MLE",
                                marker = list(color = "red", size = 11, symbol = "x"))
      pl |> layout(title = paste0(m$dist, " log-likelihood surface \u2013 ", eng$var_label()),
                   xaxis = list(title = nm[1]), yaxis = list(title = nm[2]),
                   legend = list(orientation = "h", y = -0.18)) |> .theme_p()
    })
    output$contour_note <- renderUI({
      m <- meta(); f <- fit(); rho <- m$vcov[1, 2] / sqrt(m$vcov[1, 1] * m$vcov[2, 2])
      helpText(sprintf(paste0("Reading the plot: the red cross is the MLE (the summit). Each coloured curve is the boundary of a ",
                              "joint confidence region, i.e. all (%s, %s) pairs with \u2113 \u2265 \u2113\u0302 \u2212 \u00bd\u03c7\u00b2\u2082,\u2090 (Wilks). ",
                              "The dashed Wald ellipse is the quadratic approximation from the Fisher information; where it departs from the ",
                              "likelihood contour, the surface is non-quadratic. Estimated parameter correlation: %.3f."),
                       m$par_names[1], m$par_names[2], rho))
    })
    
    output$surface3d <- renderPlotly({
      f <- fit(); m <- meta(); g <- grid(); p <- f$params
      zz <- switch(input$zmode, rel = g$rel, abs = g$z, dev = -2 * g$rel)
      zt <- switch(input$zmode, rel = "\u2113 \u2212 \u2113\u0302", abs = "\u2113", dev = "Deviance")
      z0 <- switch(input$zmode, rel = 0, abs = f$loglik, dev = 0)
      plot_ly() |>
        add_surface(x = g$a, y = g$b, z = t(zz), colorscale = "Viridis", showscale = FALSE,
                    hovertemplate = "x=%{x:.4g}<br>y=%{y:.4g}<br>z=%{z:.2f}<extra></extra>") |>
        add_trace(type = "scatter3d", mode = "markers", x = p[[1]], y = p[[2]], z = z0,
                  marker = list(size = 6, color = "red"), name = "MLE") |>
        layout(title = paste0(m$dist, " \u2013 ", zt, " surface"),
               scene = list(xaxis = list(title = m$par_labels[1]), yaxis = list(title = m$par_labels[2]),
                            zaxis = list(title = zt)), showlegend = FALSE) |> .theme_p()
    })
    
    prof_data <- reactive({
      f <- fit(); m <- meta(); r <- input$range_se
      lapply(1:2, function(i) {
        p <- f$params[[i]]; s <- f$se[[i]]
        lo <- p - r * s; if (is.finite(m$lb[i])) lo <- max(lo, m$lb[i] + 1e-6 * abs(p))
        th <- sort(unique(c(seq(lo, p + r * s, length.out = 41), p)))
        list(theta = th, rel = m$profile_fns[[i]](th) - f$loglik)
      })
    })
    prof_plot <- function(i) renderPlotly({
      f <- fit(); m <- meta(); d <- prof_data()[[i]]; p <- f$params[[i]]; s <- f$se[[i]]
      c1 <- -0.5 * qchisq(m$level, 1)
      pl <- plot_ly() |>
        add_lines(x = d$theta, y = d$rel, name = "Profile \u2113p \u2212 \u2113\u0302", line = list(color = "#1f77b4", width = 3)) |>
        add_lines(x = d$theta, y = -0.5 * ((d$theta - p) / s)^2, name = "Wald (quadratic)",
                  line = list(color = "#ff7f0e", dash = "dash", width = 2)) |>
        add_lines(x = range(d$theta), y = c(c1, c1), name = paste0(100 * m$level, "% cut-off"),
                  line = list(color = "grey40", dash = "dot"))
      pr <- f$profile_ci[i, ]; wa <- f$wald_ci[i, ]
      for (v in pr[is.finite(pr)]) pl <- pl |> add_lines(x = c(v, v), y = c(min(d$rel, c1 * 2), 0), showlegend = FALSE,
                                                         line = list(color = "#1f77b4", width = 1), hoverinfo = "skip")
      for (v in wa[is.finite(wa)]) pl <- pl |> add_lines(x = c(v, v), y = c(min(d$rel, c1 * 2), 0), showlegend = FALSE,
                                                         line = list(color = "#ff7f0e", width = 1, dash = "dash"), hoverinfo = "skip")
      pl |> layout(title = paste("Profile likelihood:", m$par_labels[i]), xaxis = list(title = m$par_labels[i]),
                   yaxis = list(title = "Relative log-likelihood", range = c(min(c1 * 3, min(d$rel)), 0.3)),
                   legend = list(orientation = "h", y = -0.25)) |> .theme_p()
    })
    output$prof1 <- prof_plot(1); output$prof2 <- prof_plot(2)
    
    output$prof_tbl <- renderTable({
      f <- fit(); m <- meta()
      do.call(rbind, lapply(1:2, function(i) {
        p <- f$params[[i]]; w <- f$wald_ci[i, ]; q <- f$profile_ci[i, ]
        data.frame(Parameter = m$par_labels[i], MLE = p, SE = f$se[[i]],
                   `Wald lower` = w[[1]], `Wald upper` = w[[2]],
                   `Profile lower` = q[[1]], `Profile upper` = q[[2]],
                   `Asymmetry (upper gap / lower gap)` = (q[[2]] - p) / (p - q[[1]]),
                   check.names = FALSE)
      }))
    }, digits = 4, striped = TRUE, bordered = TRUE)
    output$prof_note <- renderUI({
      f <- fit(); m <- meta()
      asy <- (f$profile_ci[, 2] - f$params) / (f$params - f$profile_ci[, 1])
      helpText(sprintf(paste0("An asymmetry ratio of 1 means a symmetric interval (Wald-like). Here the ratios are %s. ",
                              "With n = %s the likelihood is close to quadratic; the intervals diverge most for small samples ",
                              "(e.g. annual maxima, n \u2248 51) and for bounded parameters (shape, rate, scale, sd)."),
                       paste(sprintf("%.3f", asy), collapse = " and "), format(m$n, big.mark = ",")))
    })
    
    # ---------------------------------------------------------- Tab 4 Part 2
    xs <- reactive({ s <- eng$series(); s })
    xsort <- reactive(sort(xs()$x))
    pit <- reactive({ u <- meta()$cdf(xs()$x); pmin(pmax(u, 1e-12), 1 - 1e-12) })
    resid_q <- reactive(qnorm(pit()))                     # Dunn-Smyth / PIT normal-score residuals
    
    thin_idx <- function(n, k = 3000) {
      if (n <= k + 200) return(seq_len(n))
      sort(unique(c(round(seq(1, n, length.out = k)), 1:100, (n - 99):n)))
    }
    
    output$qq <- renderPlotly({
      m <- meta(); xv <- xsort(); n <- length(xv); i <- seq_len(n); idx <- thin_idx(n)
      if (input$qq_type == "qq") {
        th <- m$qf((i - 0.5) / n); lim <- range(c(th, xv))
        pl <- plot_ly()
        if (isTRUE(input$envelope)) {
          lo <- m$qf(qbeta(0.025, i, n - i + 1)); hi <- m$qf(qbeta(0.975, i, n - i + 1))
          pl <- pl |> add_lines(x = th[idx], y = lo[idx], line = list(color = "rgba(0,0,0,0)"), showlegend = FALSE, hoverinfo = "skip") |>
            add_lines(x = th[idx], y = hi[idx], fill = "tonexty", fillcolor = "rgba(31,119,180,0.18)",
                      line = list(color = "rgba(0,0,0,0)"), name = "95% envelope", hoverinfo = "skip")
        }
        pl |> add_lines(x = lim, y = lim, name = "y = x", line = list(color = "red", dash = "dash")) |>
          add_trace(type = "scattergl", mode = "markers", x = th[idx], y = xv[idx], name = "Quantiles",
                    marker = list(size = 5, color = "#1f77b4")) |>
          layout(title = paste0("Q-Q plot: empirical vs fitted ", m$dist), xaxis = list(title = "Theoretical quantiles"),
                 yaxis = list(title = "Empirical quantiles"), legend = list(orientation = "h", y = -0.15)) |> .theme_p()
      } else {
        th <- (i - 0.5) / n; em <- m$cdf(xv)
        plot_ly() |> add_lines(x = c(0, 1), y = c(0, 1), name = "y = x", line = list(color = "red", dash = "dash")) |>
          add_trace(type = "scattergl", mode = "markers", x = th[idx], y = em[idx], name = "P-P",
                    marker = list(size = 5, color = "#1f77b4")) |>
          layout(title = paste0("P-P plot: empirical vs fitted ", m$dist, " CDF"),
                 xaxis = list(title = "Empirical probability (i \u2212 0.5)/n"), yaxis = list(title = "Fitted CDF F(x\u1d62)"),
                 legend = list(orientation = "h", y = -0.15)) |> .theme_p()
      }
    })
    output$qq_note <- renderUI(helpText(
      "Good fit = points follow the red line. Curvature at the ends flags tail misfit (too light/heavy tails); ",
      "an S-shape flags skewness mismatch. The blue band is the pointwise 95% range of each order statistic ",
      "if the fitted model were true (via Beta order-statistic distribution). Large n plots are thinned to ",
      "~3,000 points (all extreme tail points kept)."))
    
    output$res_time <- renderPlotly({
      r <- resid_q(); s <- xs(); n <- length(r); idx <- thin_idx(n, 4000)
      plot_ly() |> add_trace(type = "scattergl", mode = "markers", x = s$date[idx], y = r[idx], name = "Residuals",
                             marker = list(size = 3, color = "#1f77b4", opacity = 0.6)) |>
        add_lines(x = range(s$date), y = c(1.96, 1.96), line = list(color = "red", dash = "dot"), showlegend = FALSE) |>
        add_lines(x = range(s$date), y = c(-1.96, -1.96), line = list(color = "red", dash = "dot"), showlegend = FALSE) |>
        layout(title = "Normal-score residuals over time", xaxis = list(title = "Date"),
               yaxis = list(title = "r = \u03a6\u207b\u00b9(F(x))")) |> .theme_p()
    })
    output$res_hist <- renderPlotly({
      r <- resid_q(); xx <- seq(-4, 4, length.out = 200)
      plot_ly() |> add_histogram(x = r, histnorm = "probability density", nbinsx = 40, name = "Residuals",
                                 marker = list(color = "rgba(31,119,180,0.6)")) |>
        add_lines(x = xx, y = dnorm(xx), name = "N(0,1)", line = list(color = "red")) |>
        layout(title = "Residual distribution vs N(0,1)", xaxis = list(title = "Residual"),
               yaxis = list(title = "Density"), legend = list(orientation = "h", y = -0.25)) |> .theme_p()
    })
    output$res_qq <- renderPlotly({
      r <- sort(resid_q()); n <- length(r); th <- qnorm((seq_len(n) - 0.5) / n); idx <- thin_idx(n)
      plot_ly() |> add_lines(x = c(-4, 4), y = c(-4, 4), line = list(color = "red", dash = "dash"), name = "y = x") |>
        add_trace(type = "scattergl", mode = "markers", x = th[idx], y = r[idx], name = "Residuals",
                  marker = list(size = 4, color = "#1f77b4")) |>
        layout(title = "Normal Q-Q of residuals", xaxis = list(title = "N(0,1) quantiles"),
               yaxis = list(title = "Sample quantiles"), showlegend = FALSE) |> .theme_p()
    })
    acf_vals <- reactive({
      r <- resid_q(); L <- min(40, length(r) - 2)
      a <- acf(r, lag.max = L, plot = FALSE); data.frame(lag = a$lag[-1], acf = a$acf[-1])
    })
    output$res_acf <- renderPlotly({
      a <- acf_vals(); b <- 1.96 / sqrt(length(resid_q()))
      plot_ly(a, x = ~lag, y = ~acf, type = "bar", name = "ACF", marker = list(color = "#1f77b4")) |>
        add_lines(x = range(a$lag), y = c(b, b), line = list(color = "red", dash = "dot"), showlegend = FALSE) |>
        add_lines(x = range(a$lag), y = c(-b, -b), line = list(color = "red", dash = "dot"), showlegend = FALSE) |>
        layout(title = "Residual autocorrelation (ACF)", xaxis = list(title = "Lag (observations)"),
               yaxis = list(title = "ACF"), showlegend = FALSE) |> .theme_p()
    })
    
    # ---- Goodness-of-fit statistics
    gof <- reactive({
      m <- meta(); f <- fit(); n <- m$n; xv <- xsort(); F <- pmin(pmax(m$cdf(xv), 1e-12), 1 - 1e-12); i <- seq_len(n)
      D <- max(pmax(i / n - F, F - (i - 1) / n))
      W2 <- 1 / (12 * n) + sum((F - (2 * i - 1) / (2 * n))^2)
      A2 <- -n - mean((2 * i - 1) * (log(F) + log(1 - rev(F))))
      ppcc <- cor(xv, m$qf((i - 0.5) / n))
      r <- resid_q(); rho <- acf(r, lag.max = min(100, n - 2), plot = FALSE)$acf[-1]
      cut <- which(rho < 0)[1]; K <- if (is.na(cut)) length(rho) else max(cut - 1, 0)
      ess <- max(1, n / (1 + 2 * sum(rho[seq_len(K)])))
      lb <- Box.test(r, lag = min(10, n - 2), type = "Ljung-Box")
      data.frame(Statistic = c("Sample size n", "Log-likelihood \u2113\u0302", "AIC", "BIC",
                               "KS distance D", "KS 5% critical value (known params, ~1.358/\u221an)",
                               "Cram\u00e9r\u2013von Mises W\u00b2", "Anderson\u2013Darling A\u00b2",
                               "Q-Q correlation (PPCC)", "Residual mean (target 0)", "Residual sd (target 1)",
                               "Residual lag-1 autocorrelation", "Ljung\u2013Box p-value (10 lags)",
                               "Effective sample size n_eff", "SE inflation factor \u221a(n / n_eff)"),
                 Value = c(n, f$loglik, m$aic, m$bic, D, 1.358 / sqrt(n), W2, A2, ppcc, mean(r), sd(r),
                           rho[1], lb$p.value, ess, sqrt(n / ess)))
    })
    boot <- reactiveVal(NULL)
    observeEvent(list(fit()), boot(NULL))
    observeEvent(input$run_boot, {
      m <- meta(); f <- fit(); n <- m$n; ff <- eng$fit_fn(); B <- input$B
      D_obs <- gof()$Value[gof()$Statistic == "KS distance D"]
      Ds <- numeric(B)
      withProgress(message = "Parametric bootstrap", value = 0, {
        for (b in seq_len(B)) {
          xb <- m$qf(runif(n)); fb <- tryCatch(ff(xb, level = m$level, ci = FALSE), error = function(e) NULL)
          if (!is.null(fb)) { xb <- sort(xb); Fb <- attr(fb, "meta")$cdf(xb); i <- seq_len(n)
          Ds[b] <- max(pmax(i / n - Fb, Fb - (i - 1) / n)) } else Ds[b] <- NA
          incProgress(1 / B)
        }
      })
      Ds <- Ds[is.finite(Ds)]
      boot(list(p = (1 + sum(Ds >= D_obs)) / (length(Ds) + 1), B = length(Ds), q95 = unname(quantile(Ds, 0.95))))
    })
    output$gof_tbl <- renderTable({
      g <- gof(); g$Value <- vapply(seq_len(nrow(g)), function(k) .fmt(g$Value[k], 5), "")
      b <- boot()
      if (!is.null(b)) g <- rbind(g, data.frame(Statistic = c(sprintf("Bootstrap KS p-value (B = %d)", b$B), "Bootstrap 95th percentile of D"),
                                                Value = c(.fmt(b$p, 3), .fmt(b$q95, 5))))
      g
    }, striped = TRUE, bordered = TRUE, align = "lr")
    output$cmp_tbl <- renderTable({
      x <- eng$series()$x; lv <- meta()$level
      out <- do.call(rbind, lapply(DIST_CHOICES, function(d) {
        f <- get_mle_fn(d)(x, level = lv, ci = FALSE); m <- attr(f, "meta")
        data.frame(Distribution = d, `Log-lik` = f$loglik, AIC = m$aic, BIC = m$bic, check.names = FALSE)
      }))
      out$`Delta AIC` <- out$AIC - min(out$AIC); out$Rank <- rank(out$AIC)
      out
    }, digits = 1, striped = TRUE, bordered = TRUE)
    output$gof_note <- renderUI({
      g <- gof(); ess <- g$Value[g$Statistic == "Effective sample size n_eff"]; n <- meta()$n
      helpText(sprintf(paste0("Interpretation: with very large n, any formal test rejects trivial departures, so judge the fit by the ",
                              "effect size (KS D, PPCC close to 1) and by the plots. The residual ACF/Ljung\u2013Box reveal temporal dependence that ",
                              "breaks the i.i.d. assumption: the effective sample size is about %s of n = %s, so standard errors and Wald/profile ",
                              "intervals should be widened by the inflation factor shown."), format(round(ess), big.mark = ","), format(n, big.mark = ",")))
    })
    output$res_note <- renderUI(helpText(
      "Residuals are probability-integral-transform normal scores r = \u03a6\u207b\u00b9(F\u0302(x)); under a correct model they are ",
      "i.i.d. N(0,1). Look for: trends/seasonal waves over time, non-normal shape (histogram, Q-Q), and significant ACF spikes ",
      "(temporal dependence)."))
  })
}
# =============================================================================
# UI for Tab 3 (part = "surface") and Tab 4 Part 2 (part = "diag")
# =============================================================================
mod_surface_diag2_ui <- function(id, part = c("surface", "diag")) {
  ns <- NS(id); part <- match.arg(part)
  if (part == "surface") {
    sidebarLayout(
      sidebarPanel(width = 3,
                   uiOutput(ns("banner_s")),
                   sliderInput(ns("range_se"), "Grid half-width (\u00b1 standard errors)", 2, 8, 4, step = 0.5),
                   sliderInput(ns("grid_n"), "Grid resolution (points per axis)", 30, 100, 50, step = 10),
                   checkboxGroupInput(ns("overlays"), "Overlays on the contour plot",
                                      c("MLE marker" = "mle", "Likelihood-ratio confidence regions" = "lik", "95% Wald ellipse" = "wald"),
                                      selected = c("mle", "lik", "wald")),
                   radioButtons(ns("zmode"), "3-D surface height",
                                c("Relative log-likelihood" = "rel", "Log-likelihood" = "abs", "Deviance (-2 x relative)" = "dev"))
      ),
      mainPanel(width = 9,
                guide_box("How to read this tab",
                          tags$ul(tags$li(strong("2-D contour:"), " a map of the log-likelihood. The red cross is the maximum (the MLE); the rings are confidence regions. Tight, round rings = precise estimates."),
                                  tags$li(strong("3-D surface:"), " the same surface as a hill. Drag to rotate; the MLE sits at the summit."),
                                  tags$li(strong("Profile likelihood:"), " one parameter at a time. Where the blue curve crosses the dotted line gives the profile confidence interval; the orange dashed parabola is the Wald approximation.")),
                          p(class = "mb-0 text-muted", "Use the sliders on the left to zoom in or out. Results come from the fit made in Tab 2.")),
                tabsetPanel(type = "pills",
                            tabPanel("2-D contour", br(), plotlyOutput(ns("contour"), height = "520px"), uiOutput(ns("contour_note"))),
                            tabPanel("3-D surface", br(), plotlyOutput(ns("surface3d"), height = "560px")),
                            tabPanel("Profile likelihood", br(),
                                     fluidRow(column(6, plotlyOutput(ns("prof1"), height = "380px")),
                                              column(6, plotlyOutput(ns("prof2"), height = "380px"))),
                                     br(), tableOutput(ns("prof_tbl")), uiOutput(ns("prof_note"))))
      )
    )
  } else {
    tagList(
      uiOutput(ns("banner_d")),
      guide_box("How to judge whether the fit is good",
                tags$ul(tags$li(strong("Q-Q / P-P:"), " points on the red line = good fit; curved ends = the tails are wrong."),
                        tags$li(strong("Residuals:"), " should look like random N(0,1) noise. Waves over time or ACF spikes show temporal dependence."),
                        tags$li(strong("Goodness-of-fit:"), " numeric tests, a bootstrap KS test, the effective sample size, and an AIC table comparing all three distributions."))),
      tabsetPanel(type = "pills",
                  tabPanel("Q-Q / P-P", br(),
                           fluidRow(column(3, radioButtons(ns("qq_type"), "Plot", c("Q-Q plot" = "qq", "P-P plot" = "pp")),
                                           checkboxInput(ns("envelope"), "Show 95% envelope (Q-Q)", TRUE)),
                                    column(9, plotlyOutput(ns("qq"), height = "460px"))),
                           uiOutput(ns("qq_note"))),
                  tabPanel("Residuals", br(),
                           fluidRow(column(6, plotlyOutput(ns("res_time"), height = "340px")),
                                    column(6, plotlyOutput(ns("res_hist"), height = "340px"))),
                           fluidRow(column(6, plotlyOutput(ns("res_qq"), height = "340px")),
                                    column(6, plotlyOutput(ns("res_acf"), height = "340px"))),
                           uiOutput(ns("res_note"))),
                  tabPanel("Goodness-of-fit", br(),
                           fluidRow(column(7, h5("Goodness-of-fit statistics"), tableOutput(ns("gof_tbl"))),
                                    column(5, h5("Parametric bootstrap KS test"),
                                           sliderInput(ns("B"), "Bootstrap replicates", 50, 500, 100, step = 50),
                                           actionButton(ns("run_boot"), "Run bootstrap", icon = icon("shuffle"), class = "btn-primary"),
                                           br(), br(), h5("Candidate distributions (same data)"), tableOutput(ns("cmp_tbl")))),
                           uiOutput(ns("gof_note")))
      )
    )
  }
}
