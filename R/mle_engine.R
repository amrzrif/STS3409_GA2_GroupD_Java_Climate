# =============================================================================
# R/mod_mle_engine.R  --  MLE Engine (Tab 2) + Summary tables (Tab 4)
# =============================================================================

# Profile-CI asymmetry (upper gap / lower gap); 1 = symmetric. Intervals count as "agreeing" with Wald only if symmetric.
ci_asym  <- function(f) (f$profile_ci[, 2] - f$params) / (f$params - f$profile_ci[, 1])
ci_agree <- function(f) { a <- ci_asym(f); all(is.finite(a)) && all(a > 0) && all(abs(log(a)) < log(1.1)) }

mod_mle_engine_ui <- function(id, part = c("engine", "summary")) {
  ns <- NS(id); part <- match.arg(part)
  if (part == "engine") {
    sidebarLayout(
      sidebarPanel(width = 3,
        h5(class = "step-h", span(class = "step-n", "1"), "Climate variable"),
        selectInput(ns("var"), NULL, VAR_CHOICES),
        h5(class = "step-h", span(class = "step-n", "2"), "Data to fit"),
        selectInput(ns("mode"), NULL, MODE_CHOICES),
        conditionalPanel(sprintf("input['%s'] == 'season'", ns("mode")),
                         selectInput(ns("season"), "Which monsoon season?", SEASON_CHOICES)),
        uiOutput(ns("mode_hint")),
        h5(class = "step-h", span(class = "step-n", "3"), "Distribution"),
        selectInput(ns("dist"), NULL, DIST_CHOICES, selected = VAR_INFO[[1]]$default_dist),
        h5(class = "step-h", span(class = "step-n", "4"), "Confidence level"),
        sliderInput(ns("level"), NULL, 0.80, 0.99, 0.95, step = 0.01),
        uiOutput(ns("stale")),
        actionButton(ns("run"), "Run MLE", icon = icon("play"), class = "btn-primary btn-lg w-100")
      ),
      mainPanel(width = 9,
        guide_box("How to use this tab",
          tags$ol(tags$li("Pick a variable, the data subset and a distribution on the left (the defaults are a sensible start)."),
                  tags$li("Press ", strong("Run MLE"), ". The numbers below, and Tabs 3 and 4, update to this fit."),
                  tags$li("Read the plain-English summary first, then the tables for the details.")),
          p(class = "mb-0 text-muted", "Tip: if you change a setting and the orange warning appears, the results shown are still the old fit until you press Run MLE again.")),
        uiOutput(ns("headline")),
        uiOutput(ns("why")),
        uiOutput(ns("interpret")),
        fluidRow(
          column(6, card_box("MLE parameter estimates", tableOutput(ns("par_tbl")),
                             helpText("Std. error = square root of the diagonal of the inverse observed Fisher information."))),
          column(6, card_box("Model summary", tableOutput(ns("sum_tbl")),
                             helpText("AIC/BIC: lower is better when comparing distributions on the same data.")))),
        card_box("Score function at the MLE", tableOutput(ns("score_tbl")),
                 helpText("The score is the derivative of the log-likelihood. At a true maximum it is zero, so values near 0 confirm the optimiser found the MLE.")),
        card_box("Log-likelihood being maximised", uiOutput(ns("eq")))
      )
    )
  } else {
    tagList(
      uiOutput(ns("headline2")),
      fluidRow(column(5, card_box("Observed Fisher information  J(\u03b8\u0302) = \u2212Hessian", tableOutput(ns("fisher_tbl")),
                                  helpText("Large values = the likelihood is sharply peaked = the parameter is precisely estimated.")),
                      card_box("Variance\u2013covariance matrix  J\u207b\u00b9", tableOutput(ns("vcov_tbl")))),
               column(7, card_box("Standard errors and confidence intervals", tableOutput(ns("ci_tbl")),
                                  helpText("Wald = estimate \u00b1 z \u00d7 SE (always symmetric). Profile = all values whose profile log-likelihood is within \u00bd\u03c7\u00b2\u2081 of the maximum (can be asymmetric). ",
                                           "An asymmetry far from 1 means the Wald interval is not reliable; prefer the profile interval.")),
                      uiOutput(ns("ci_msg"))))
    )
  }
}

mod_mle_engine_server <- function(id, dat) {
  moduleServer(id, function(input, output, session) {
    observeEvent(input$var, updateSelectInput(session, "dist", selected = VAR_INFO[[input$var]]$default_dist))

    cur <- reactive(list(var = input$var, dist = input$dist, mode = input$mode,
                         season = if (identical(input$mode, "season")) input$season else NULL, level = input$level))
    last <- reactiveVal(NULL)
    observeEvent(input$run, last(isolate(cur())), ignoreNULL = FALSE, priority = 10)
    output$stale <- renderUI({
      if (!is.null(last()) && !identical(last(), cur()))
        div(class = "alert alert-warning py-2 small", icon("triangle-exclamation"),
            " Settings changed. Press ", strong("Run MLE"), " to update the results.")
    })
    output$mode_hint <- renderUI(helpText(MODE_HINT[[input$mode]]))
                         
    res <- eventReactive(input$run, {
      s <- get_series(dat, input$var, input$mode, input$season %||% "Wet")
      validate(need(nrow(s) >= 10, "Too few observations in this subset."))
      f <- tryCatch(get_mle_fn(input$dist)(s$x, level = input$level),
                    error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL })
      req(f)
      list(fit = f, series = s, dist = input$dist, var = input$var, var_label = VAR_INFO[[input$var]]$label,
           mode = input$mode, subset = subset_label(input$mode, input$season %||% "Wet"),
           fit_fn = get_mle_fn(input$dist))
    }, ignoreNULL = FALSE)

    hl <- function() renderUI({
      r <- res()
      div(class = "alert alert-success py-2", strong(r$dist), " fitted to ", strong(r$var_label), " \u2013 ", r$subset,
          " (n = ", format(nrow(r$series), big.mark = ","), ")")
    })
    output$headline <- hl(); output$headline2 <- hl()
    
    output$why <- renderUI({
      r <- res(); def <- VAR_INFO[[r$var]]$default_dist
      div(class = "why-box", strong("Why this model? "), VAR_WHY[[r$var]], br(), em(DIST_WHAT[[r$dist]]),
          if (r$dist != def) span(class = "text-muted", " (You chose a non-default distribution for this variable; compare it with the others in Tab 4 > Goodness-of-fit.)"))
    })

    # ---- plain-English summary ------------------------------------------------
    output$interpret <- renderUI({
      r <- res(); f <- r$fit; m <- attr(f, "meta"); x <- sort(r$series$x); n <- length(x)
      est <- paste(sprintf("%s = %.4g", m$par_labels, f$params), collapse = ";  ")
      ci_line <- if (any(!is.finite(ci_asym(f)))) "A profile interval could not be computed for one parameter (it may hit the parameter boundary)."
        else if (ci_agree(f)) "The profile confidence intervals are nearly symmetric, so the likelihood is close to a bell shape and the Wald interval is reliable."
        else sprintf("The profile intervals are lopsided (upper/lower gap ratio: %s), so the symmetric Wald interval is not reliable. Prefer the profile interval (Tab 3 > Profile likelihood).",
                     paste(sprintf("%.2f", ci_asym(f)), collapse = " and "))
      ppcc <- tryCatch(cor(x, m$qf((seq_len(n) - 0.5) / n)), error = function(e) NA_real_)
      fit_line <- if (!is.finite(ppcc)) "Fit quality could not be assessed."
        else if (ppcc > 0.995) sprintf("The fitted distribution tracks the data very closely (Q-Q correlation %.4f).", ppcc)
        else if (ppcc > 0.98) sprintf("The fit is reasonable but not perfect (Q-Q correlation %.4f); check the tails in Tab 4.", ppcc)
        else sprintf("The fit shows clear misfit (Q-Q correlation %.4f). Inspect Tab 4 and consider another distribution.", ppcc)
      dep_line <- if (r$mode %in% c("annmax","annmin"))
        "Annual values are less dependent than daily ones, but not necessarily independent. Check n_eff and the SE inflation factor in Tab 4 > Goodness-of-fit."
      else "Daily values are autocorrelated, so the true uncertainty is larger than the standard errors suggest (see n_eff in Tab 4)."
      div(class = "alert alert-info", strong("In plain English"),
          tags$ul(class = "mb-0 mt-1", tags$li(strong("Estimates: "), est), tags$li(ci_line), tags$li(fit_line), tags$li(dep_line)))
    })

    output$par_tbl <- renderTable({
      r <- res(); f <- r$fit; m <- attr(f, "meta")
      data.frame(Parameter = m$par_labels, MLE = unname(f$params), `Std. error` = unname(f$se), check.names = FALSE)
    }, digits = 5, striped = TRUE, bordered = TRUE)
    output$sum_tbl <- renderTable({
      f <- res()$fit; m <- attr(f, "meta")
      ref <- if (!is.null(m$root_par)) m$root_par else f$params
      op <- if (length(m$optim_par) == 2 && all(is.finite(m$optim_par))) max(abs(m$optim_par - ref) / abs(ref)) else NA
      data.frame(Quantity = c("Log-likelihood", "AIC", "BIC", "optim(BFGS) vs closed-form score root (max rel. diff.)"),
                 Value = c(sprintf("%.3f", f$loglik), sprintf("%.2f", m$aic), sprintf("%.2f", m$bic),
                           if (is.na(op)) "n/a" else sprintf("%.2e", op)))
    }, striped = TRUE, bordered = TRUE)
    output$score_tbl <- renderTable({
      f <- res()$fit; m <- attr(f, "meta")
      data.frame(Parameter = m$par_labels, `Score at MLE` = unname(f$score), check.names = FALSE)
    }, digits = 3, striped = TRUE, bordered = TRUE, digits_format = NULL)
    output$eq <- renderUI({
      d <- res()$dist
      withMathJax(helpText(switch(d,
        Normal = "$$\\ell(\\mu,\\sigma)=-\\tfrac n2\\ln 2\\pi-n\\ln\\sigma-\\tfrac{1}{2\\sigma^2}\\sum (x_i-\\mu)^2$$",
        Gamma = "$$\\ell(\\alpha,\\beta)=n\\alpha\\ln\\beta-n\\ln\\Gamma(\\alpha)+(\\alpha-1)\\sum\\ln x_i-\\beta\\sum x_i$$",
        Weibull = "$$\\ell(k,\\lambda)=n\\ln k-nk\\ln\\lambda+(k-1)\\sum\\ln x_i-\\sum (x_i/\\lambda)^k$$")))
    })

    output$fisher_tbl <- renderTable({ f <- res()$fit; as.data.frame(f$fisher_info) }, rownames = TRUE, digits = 4, striped = TRUE, bordered = TRUE)
    output$vcov_tbl <- renderTable({ m <- attr(res()$fit, "meta"); as.data.frame(m$vcov) }, rownames = TRUE, digits = 6, striped = TRUE, bordered = TRUE)
    output$ci_tbl <- renderTable({
      f <- res()$fit; m <- attr(f, "meta")
      data.frame(Parameter = m$par_labels, MLE = unname(f$params), SE = unname(f$se),
                 `Wald lower` = f$wald_ci[, 1], `Wald upper` = f$wald_ci[, 2],
                 `Profile lower` = f$profile_ci[, 1], `Profile upper` = f$profile_ci[, 2],
                 `Width ratio (profile/Wald)` = (f$profile_ci[, 2] - f$profile_ci[, 1]) / (f$wald_ci[, 2] - f$wald_ci[, 1]),
                 check.names = FALSE)
    }, digits = 5, striped = TRUE, bordered = TRUE)
    output$ci_msg <- renderUI({
      ok <- ci_agree(res()$fit)
      div(class = paste("alert", if (ok) "alert-success" else "alert-warning", "py-2"),
          if (ok) "Both interval types agree: the Wald approximation is adequate here."
          else "The intervals disagree: the likelihood is not symmetric, so report the profile interval.")
    })

    list(fit = reactive(res()$fit), series = reactive(res()$series), dist = reactive(res()$dist),
         var = reactive(res()$var), var_label = reactive(res()$var_label),
         subset_label = reactive(res()$subset), mode = reactive(res()$mode), fit_fn = reactive(res()$fit_fn))
  })
}
