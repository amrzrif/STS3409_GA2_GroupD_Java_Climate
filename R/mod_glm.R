# ==============================================================================
# R/mod_glm.R -- Shiny Module for Tab 6: General Linear Models (GLM)
# Follows the exact UI/UX conventions of mle_engine.R & ui.R
# ==============================================================================

mod_glm_ui <- function(id) {
  ns <- NS(id)
  sidebarLayout(
    sidebarPanel(width = 3,
                 h5(class = "step-h", span(class = "step-n", "1"), "Time scale & analysis"),
                 selectInput(ns("mode"), NULL, GLM_MODE_CHOICES, selected = "daily"),
                 uiOutput(ns("mode_note")),
                 
                 h5(class = "step-h", span(class = "step-n", "2"), "Response variable (Y)"),
                 selectInput(ns("response"), NULL, VAR_CHOICES, selected = "evap_mm_day"),
                 
                 conditionalPanel(
                   sprintf("input['%s'] == 'annual_count'", ns("mode")),
                   selectInput(ns("extreme_dir"), "Extreme event definition",
                               c("Upper tail (>= quantile)" = "upper",
                                 "Lower tail (<= quantile)" = "lower"),
                               selected = "upper"),
                   sliderInput(ns("extreme_prob"), "Extreme tail level (0.95 = top/bottom 5%)",
                               min = 0.90, max = 0.99, value = 0.95, step = 0.01)
                 ),
                 
                 h5(class = "step-h", span(class = "step-n", "3"), "Predictors (X)"),
                 checkboxGroupInput(
                   ns("predictors"), NULL,
                   choices  = c("Time trend (year_c = year - 1964)" = "year_c",
                                "Monsoon season (factor: Dry ref.)" = "season",
                                "Specific humidity (g/kg)"          = "qair_g_kg",
                                "Shortwave radiation (W/m\u00b2)"   = "sw_rad_wm2"),
                   selected = c("year_c", "season", "qair_g_kg", "sw_rad_wm2")
                 ),
                 conditionalPanel(
                   sprintf("input['%s'] == 'daily' || input['%s'] == 'monthly'", ns("mode"), ns("mode")),
                   checkboxInput(ns("interaction"), "Include Year \u00d7 Season interaction (ANCOVA slope check)", value = FALSE)
                 ),
                 
                 h5(class = "step-h", span(class = "step-n", "4"), "Family & link function"),
                 selectInput(ns("family_key"), NULL, GLM_FAMILY_CONT, selected = "gamma_log"),
                 
                 h5(class = "step-h", span(class = "step-n", "5"), "Confidence level"),
                 sliderInput(ns("level"), NULL, min = 0.80, max = 0.99, value = 0.95, step = 0.01),
                 
                 uiOutput(ns("stale")),
                 actionButton(ns("run"), "Fit GLM", icon = icon("play"), class = "btn-primary btn-lg w-100")
    ),
    
    mainPanel(width = 9,
              guide_box("How to use this tab",
                        tags$ol(
                          tags$li("Choose a ", strong("time scale"), " (daily, monthly mean, annual mean, or annual extreme-event day counts), response variable, and predictors."),
                          tags$li("Select an appropriate ", strong("distribution family and link function"), " (e.g., Gamma with log link for right-skewed evapotranspiration/radiation; Poisson or Negative Binomial for annual extreme counts)."),
                          tags$li("Press ", strong("Fit GLM"), " to update the coefficient table, family comparison, diagnostic plots, and Cook's distance influential-point analysis.")
                        ),
                        p(class = "mb-0 text-muted",
                          "Tip: Use the 'Compare All Families' sub-tab to verify whether Gamma or Negative Binomial achieves a lower AIC than a default Gaussian or Poisson model.")
              ),
              
              uiOutput(ns("headline")),
              uiOutput(ns("why_box")),
              uiOutput(ns("interpret")),
              
              tabsetPanel(type = "pills", id = ns("subtabs"),
                          # ---- Sub-tab 1: Coefficients & Model Fit -----------------------------
                          tabPanel("Coefficients & Fit", br(),
                                   card_box("GLM coefficient estimates",
                                            tableOutput(ns("coef_tbl")),
                                            helpText("For log-link models, Exp(Est.) gives the baseline expected mean for the Intercept and the multiplicative factor per unit increase in X for predictors; % Change = (Exp(Est.) - 1) x 100%.")),
                                   fluidRow(
                                     column(6, card_box("Model fit & autocorrelation check",
                                                        tableOutput(ns("fit_tbl")),
                                                        helpText("Deviance explained = 1 - Residual Deviance / Null Deviance. Lag-1 residual autocorrelation r1 and effective sample size n_eff warn when daily dependence inflates apparent significance."))),
                                     column(6, card_box("Analysis of deviance (sequential tests)",
                                                        tableOutput(ns("anova_tbl")),
                                                        helpText("Sequential F-tests (Gaussian/Gamma) or likelihood-ratio Chi-square tests (Poisson/NB) assessing whether each term reduces deviance.")))
                                   ),
                                   card_box("Model specification", uiOutput(ns("eq_box")))
                          ),
                          
                          # ---- Sub-tab 2: Compare All Families ---------------------------------
                          tabPanel("Compare All Families", br(),
                                   uiOutput(ns("best_family_msg")),
                                   card_box("Comparison across candidate GLM families and link functions",
                                            tableOutput(ns("compare_tbl")),
                                            helpText("All models use the exact same untransformed response, predictors, and subset. Use AIC/BIC (lower is better) to compare across different families; Residual Deviance is only directly comparable across links within the same family. For count models, Dispersion >> 1 indicates overdispersion (prefer Negative Binomial)."))
                          ),
                          
                          # ---- Sub-tab 3: Diagnostic Plots -------------------------------------
                          tabPanel("Diagnostic Plots", br(),
                                   fluidRow(
                                     column(6, card_box("1. Deviance residuals vs. fitted",
                                                        plotlyOutput(ns("p_resid"), height = "370px"),
                                                        helpText("Teal curve shows binned mean residual. Flat scatter around 0 supports the chosen link function."))),
                                     column(6, card_box("2. Normal Q-Q plot (std. deviance residuals)",
                                                        plotlyOutput(ns("p_qq"), height = "370px"),
                                                        helpText("Points close to the dashed reference line indicate well-behaved deviance residuals.")))
                                   ),
                                   fluidRow(
                                     column(6, card_box("3. Scale-Location plot",
                                                        plotlyOutput(ns("p_scale"), height = "370px"),
                                                        helpText("Flat teal trend confirms the family's variance function captures spread across fitted values."))),
                                     column(6, card_box("4. Cook's distance over time",
                                                        plotlyOutput(ns("p_cooks"), height = "370px"),
                                                        helpText("Observations above 4/n are influential. Hover spikes to inspect dates (e.g., strong El Nino / extreme monsoon periods).")))
                                   ),
                                   card_box("5. Influence plot: Leverage vs. standardized residuals (Chapter 7)",
                                            plotlyOutput(ns("p_infl"), height = "410px"),
                                            helpText("Combines hat values (threshold 2p/n) and standardized residuals (+/- 2); larger points indicate larger Cook's distance."))
                          ),
                          
                          # ---- Sub-tab 4: Influential Points & Sensitivity ---------------------
                          tabPanel("Influential Points & Sensitivity", br(),
                                   card_box("Top influential observations (ranked by Cook's distance)",
                                            DTOutput(ns("infl_dt")),
                                            helpText("Flagged using Cook's D > 4/n. Cross-check dates with historical Indonesian climate anomalies (e.g., 1982-83, 1997-98 El Nino droughts or extreme monsoon events).")),
                                   card_box("Sensitivity analysis: Refit excluding Cook's D > 4/n (Chapter 7)",
                                            uiOutput(ns("sens_msg")),
                                            tableOutput(ns("sens_tbl")),
                                            helpText("Checks whether parameter signs and magnitudes remain stable after excluding influential points; genuine climate extremes should be documented rather than blindly deleted."))
                          )
              )
    )
  )
}

mod_glm_server <- function(id, dat) {
  moduleServer(id, function(input, output, session) {
    
    fmt_pval <- function(pv, na_str = "n/a") {
      ifelse(is.na(pv), na_str,
             ifelse(pv < 1e-4, formatC(pv, format = "e", digits = 2), sprintf("%.4f", pv)))
    }
    
    # Single unified observer to avoid competing updateSelectInput() calls
    prev_mode <- reactiveVal("daily")
    prev_resp <- reactiveVal("evap_mm_day")
    
    observeEvent(list(input$mode, input$response), {
      m <- input$mode
      r <- input$response
      mode_changed <- !identical(m, prev_mode())
      resp_changed <- !identical(r, prev_resp())
      prev_mode(m); prev_resp(r)
      
      fam_choices <- if (identical(m, "annual_count")) GLM_FAMILY_COUNT else GLM_FAMILY_CONT
      cur_fam <- isolate(input$family_key)
      sel_fam <- if (mode_changed || (resp_changed && !identical(m, "annual_count"))) {
        glm_default_family(r, m)
      } else if (!is.null(cur_fam) && cur_fam %in% unname(fam_choices)) {
        cur_fam
      } else {
        glm_default_family(r, m)
      }
      updateSelectInput(session, "family_key", choices = fam_choices, selected = sel_fam)
      
      other_vars <- setdiff(c("qair_g_kg", "evap_mm_day", "sw_rad_wm2"), r)
      pred_keys <- if (m %in% c("annual_mean", "annual_count")) {
        c("year_c", other_vars)
      } else {
        c("year_c", "season", other_vars)
      }
      pred_choices <- setNames(pred_keys, unname(glm_predictor_labels[pred_keys]))
      
      cur_pred  <- isolate(input$predictors)
      keep_pred <- intersect(cur_pred, pred_keys)
      sel_pred  <- if (resp_changed) {
        pred_keys
      } else if (mode_changed && m %in% c("daily", "monthly")) {
        intersect(pred_keys, union(keep_pred, "season"))
      } else if (length(keep_pred) > 0) {
        keep_pred
      } else {
        pred_keys
      }
      updateCheckboxGroupInput(session, "predictors", choices = pred_choices, selected = sel_pred)
    }, ignoreInit = TRUE)
    
    output$mode_note <- renderUI({
      txt <- switch(input$mode,
                    daily        = "Uses all 18,627 daily records. Check r1 and n_eff in the fit summary because consecutive days are autocorrelated.",
                    monthly      = "Aggregates to 612 monthly means while keeping monsoon seasonality, reducing short-term daily dependence.",
                    annual_mean  = "Aggregates to 51 yearly means for clean long-term trend inference without seasonal cycles.",
                    annual_count = "Counts extreme days per year (n = 51) for Poisson / Negative Binomial count GLM."
      )
      helpText(txt)
    })
    
    # Stale settings warning (identical pattern to mle_engine.R)
    cur_settings <- reactive(list(
      mode         = input$mode,
      response     = input$response,
      extreme_dir  = if (identical(input$mode, "annual_count")) input$extreme_dir else NULL,
      extreme_prob = if (identical(input$mode, "annual_count")) input$extreme_prob else NULL,
      predictors   = sort(input$predictors %||% character(0)),
      interaction  = isTRUE(input$interaction) && input$mode %in% c("daily", "monthly"),
      family_key   = input$family_key,
      level        = input$level
    ))
    last_settings <- reactiveVal(NULL)
    observeEvent(input$run, last_settings(isolate(cur_settings())), ignoreNULL = FALSE, priority = 10)
    
    output$stale <- renderUI({
      if (!is.null(last_settings()) && !identical(last_settings(), cur_settings())) {
        div(class = "alert alert-warning py-2 small", icon("triangle-exclamation"),
            " Settings changed. Press ", strong("Fit GLM"), " to update results.")
      }
    })
    
    # Main reactive GLM fit
    res <- eventReactive(input$run, {
      preds <- input$predictors
      validate(need(length(preds) >= 1, "Please select at least one predictor on the left and press Fit GLM."))
      
      prep <- prepare_glm_data(
        dat,
        mode         = input$mode,
        response     = input$response,
        extreme_dir  = input$extreme_dir %||% "upper",
        extreme_prob = input$extreme_prob %||% 0.95
      )
      inter <- isTRUE(input$interaction) && input$mode %in% c("daily", "monthly")
      
      fit_obj <- tryCatch(
        fit_glm_model(prep, preds, input$family_key, include_interaction = inter, conf_level = input$level),
        error = function(e) {
          showNotification(paste("GLM fitting error:", conditionMessage(e)), type = "error", duration = 8)
          NULL
        }
      )
      req(fit_obj)
      
      comp_tbl <- compare_glm_families(prep, preds, include_interaction = inter)
      sens_obj <- run_glm_sensitivity(fit_obj)
      
      list(fit_res = fit_obj, compare_tbl = comp_tbl, sens = sens_obj)
    }, ignoreNULL = FALSE)
    
    # Headline banner
    output$headline <- renderUI({
      fr <- res()$fit_res
      y_lab <- if (fr$prep$mode == "annual_count") {
        dir_txt <- if (fr$prep$extreme_dir == "upper") ">=" else "<="
        pct_num <- if (fr$prep$extreme_dir == "upper") {
          round(fr$prep$extreme_prob * 100)
        } else {
          round((1 - fr$prep$extreme_prob) * 100)
        }
        sprintf("Annual extreme days of %s (%s %.2f, %dth pct)",
                glm_var_label(fr$prep$extreme_var), dir_txt, fr$prep$threshold_val, pct_num)
      } else {
        glm_var_label(fr$prep$response_col)
      }
      div(class = "alert alert-success py-2",
          strong(fr$meta$label), " fitted to ", strong(y_lab),
          " | Formula: ", tags$code(fr$formula_str),
          " (n = ", format(fr$metrics$n, big.mark = ","), ")")
    })
    
    # Why this family & link?
    output$why_box <- renderUI({
      fr <- res()$fit_res
      div(class = "why-box",
          strong("Why ", fr$meta$label, "? "), fr$meta$why)
    })
    
    # Plain-English interpretation
    output$interpret <- renderUI({
      fr <- res()$fit_res
      mt <- fr$metrics
      ct <- fr$coef_tbl
      
      trend_li <- NULL
      if ("year_c" %in% ct$Term) {
        row_y <- ct[ct$Term == "year_c", ]
        pv_y  <- row_y[["p-value"]]
        p_txt <- if (is.na(pv_y)) "p = n/a" else if (pv_y < 0.001) "p < 0.001" else sprintf("p = %.4f", pv_y)
        dir_w <- if (row_y$Estimate > 0) "upward" else "downward"
        scope_note <- if (isTRUE(fr$interaction)) {
          "in the reference Dry Season; see year_c:season interaction terms for Wet/Transition slope differences"
        } else {
          "controlling for other predictors"
        }
        if (isTRUE(fr$meta$is_log)) {
          pct_dec <- (exp(row_y$Estimate * 10) - 1) * 100
          trend_li <- tags$li(strong("Long-term trend (year_c): "),
                              sprintf("Estimated %s trend of %+.2f%% per decade (%s, %s).",
                                      dir_w, pct_dec, p_txt, scope_note))
        } else {
          trend_li <- tags$li(strong("Long-term trend (year_c): "),
                              sprintf("Estimated %s trend of %+.4f units per decade (%s, %s).",
                                      dir_w, row_y$Estimate * 10, p_txt, scope_note))
        }
      }
      
      disp_note <- if (fr$meta$is_count && is.finite(mt$dispersion) && mt$dispersion > 1.5) {
        sprintf(" Residual Deviance / df = %.2f (> 1.5) indicates overdispersion; consider Negative Binomial (log link).", mt$dispersion)
      } else ""
      fit_li <- tags$li(strong("Goodness-of-fit: "),
                        sprintf("Deviance explained = %.1f%%, AIC = %.1f.%s",
                                mt$pseudo_r2 * 100, mt$aic, disp_note))
      
      ac_li <- if (is.finite(mt$r1) && abs(mt$r1) > 0.3) {
        tags$li(strong("Temporal dependence caution: "),
                sprintf("Lag-1 residual autocorrelation is r1 = %.2f (n_eff \u2248 %s vs n = %s), so standard errors are optimistic; verify robustness using Monthly or Annual scales.",
                        mt$r1, format(mt$n_eff, big.mark = ","), format(mt$n, big.mark = ",")))
      } else {
        tags$li(strong("Residual independence: "),
                sprintf("Lag-1 residual autocorrelation is low (r1 = %.2f, n_eff \u2248 %s), supporting reliable standard errors.",
                        mt$r1, format(mt$n_eff, big.mark = ",")))
      }
      
      infl_li <- tags$li(strong("Influential points (Cook's D): "),
                         sprintf("%d observations (%.2f%%) exceed the 4/n threshold (max Cook's D = %.4f). Inspect dates in the Influential Points tab.",
                                 mt$n_influential, 100 * mt$n_influential / mt$n, mt$max_cooks))
      
      div(class = "alert alert-info", strong("In plain English"),
          tags$ul(class = "mb-0 mt-1", trend_li, fit_li, ac_li, infl_li))
    })
    
    # ---- Sub-tab 1 tables & equation -----------------------------------------
    output$coef_tbl <- renderTable({
      out <- res()$fit_res$coef_tbl
      out[["p-value"]] <- fmt_pval(out[["p-value"]])
      out
    }, digits = 4, na = "\u2014", striped = TRUE, bordered = TRUE, width = "100%")
    
    output$fit_tbl <- renderTable({
      mt <- res()$fit_res$metrics
      rows_q <- c("Sample size (n)", "Estimated parameters (p)", "Log-likelihood",
                  "Null deviance", "Residual deviance", "Residual df",
                  "Deviance explained (Pseudo-R\u00b2)", "AIC", "BIC",
                  "Dispersion parameter", "Residual lag-1 autocorr. (r1)",
                  "Effective sample size (n_eff)", "Converged")
      rows_v <- c(format(mt$n, big.mark = ","), as.character(mt$p),
                  if (is.finite(mt$loglik)) sprintf("%.2f", mt$loglik) else "n/a",
                  sprintf("%.2f", mt$null_deviance), sprintf("%.2f", mt$resid_deviance),
                  as.character(mt$df_residual), sprintf("%.2f%%", mt$pseudo_r2 * 100),
                  sprintf("%.2f", mt$aic), sprintf("%.2f", mt$bic),
                  sprintf("%.4f", mt$dispersion),
                  if (is.finite(mt$r1)) sprintf("%.3f", mt$r1) else "n/a",
                  format(mt$n_eff, big.mark = ","),
                  ifelse(mt$converged, "Yes", "Warning: No"))
      if (is.finite(mt$theta_nb)) {
        rows_q <- c(rows_q, "NB shape (theta)")
        rows_v <- c(rows_v, sprintf("%.3f", mt$theta_nb))
      }
      data.frame(Quantity = rows_q, Value = rows_v, stringsAsFactors = FALSE)
    }, striped = TRUE, bordered = TRUE, width = "100%")
    
    output$anova_tbl <- renderTable({
      at <- res()$fit_res$anova_tbl
      pcol <- intersect(c("Pr(>F)", "Pr(>Chi)", "Pr(Chi)"), names(at))
      if (length(pcol) == 1) {
        at[[pcol]] <- fmt_pval(at[[pcol]], na_str = "")
      }
      at
    }, digits = 3, na = "", striped = TRUE, bordered = TRUE, width = "100%")
    
    output$eq_box <- renderUI({
      withMathJax(helpText(res()$fit_res$meta$eq))
    })
    
    # ---- Sub-tab 2: Compare all families (custom column precision) -----------
    output$best_family_msg <- renderUI({
      ct <- res()$compare_tbl
      ok <- ct[is.finite(ct$AIC), , drop = FALSE]
      if (nrow(ok) == 0) {
        return(div(class = "alert alert-danger py-2", "No candidate family converged for this formula."))
      }
      best <- ok[1, ]
      cur_key <- res()$fit_res$family_key
      cls <- if (identical(best$Family_Key, cur_key)) "alert alert-success py-2" else "alert alert-warning py-2"
      da <- ct$Delta_AIC[ct$Family_Key == cur_key]
      div(class = cls,
          strong("Lowest AIC model: "), best$Model,
          sprintf(" (AIC = %.2f, Deviance explained = %.1f%%).", best$AIC, best$Deviance_Expl_Pct),
          if (!identical(best$Family_Key, cur_key) && length(da) == 1 && is.finite(da)) {
            sprintf(" Your current selection has \u0394AIC = +%.2f relative to the best candidate.", da)
          })
    })
    
    output$compare_tbl <- renderTable({
      ct <- res()$compare_tbl
      fmt <- function(x, d = 2) ifelse(is.finite(x), sprintf(paste0("%.", d, "f"), x), "n/a")
      data.frame(
        Model                = ct$Model,
        Converged            = ct$Converged,
        `Log-Lik`            = fmt(ct$LogLik, 2),
        AIC                  = fmt(ct$AIC, 2),
        `Delta AIC`          = fmt(ct$Delta_AIC, 2),
        BIC                  = fmt(ct$BIC, 2),
        `Residual Deviance`  = fmt(ct$Residual_Deviance, 2),
        `Deviance Expl. (%)` = fmt(ct$Deviance_Expl_Pct, 2),
        Dispersion           = fmt(ct$Dispersion, 4),
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    }, striped = TRUE, bordered = TRUE, width = "100%")
    
    # ---- Sub-tab 3: Diagnostic plots -----------------------------------------
    output$p_resid <- renderPlotly({ plot_glm_resid_fitted(res()$fit_res, interactive = TRUE) })
    output$p_qq    <- renderPlotly({ plot_glm_qq(res()$fit_res, interactive = TRUE) })
    output$p_scale <- renderPlotly({ plot_glm_scale_loc(res()$fit_res, interactive = TRUE) })
    output$p_cooks <- renderPlotly({ plot_glm_cooks(res()$fit_res, interactive = TRUE) })
    output$p_infl  <- renderPlotly({ plot_glm_influence(res()$fit_res, interactive = TRUE) })
    
    # ---- Sub-tab 4: Influential points DT & sensitivity analysis -------------
    output$infl_dt <- renderDT({
      d <- res()$fit_res$diag_df
      d <- d[order(d$cooks_d, decreasing = TRUE), ]
      top <- head(d, 100)
      tbl <- data.frame(
        Date          = as.character(top$date),
        Year          = top$year,
        Season        = top$season,
        Observed      = round(top$observed, 3),
        Fitted        = round(top$fitted, 3),
        `Std. Resid`  = round(top$std_resid, 3),
        Leverage      = round(top$leverage, 5),
        `Cook's D`    = round(top$cooks_d, 6),
        `Flag (>4/n)` = ifelse(top$influential, "Yes", "No"),
        check.names   = FALSE
      )
      datatable(tbl, rownames = FALSE,
                options = list(pageLength = 10, scrollX = TRUE, order = list(list(7, "desc"))))
    })
    
    output$sens_msg <- renderUI({
      s <- res()$sens
      if (!is.null(s$msg)) {
        return(div(class = "alert alert-secondary py-2", s$msg))
      }
      any_flip <- any(s$table[["Sign Changed?"]] == "Yes", na.rm = TRUE)
      div(class = if (any_flip) "alert alert-warning py-2" else "alert alert-success py-2",
          sprintf("Refitted after excluding %d influential observations (%.2f%% with Cook's D > 4/n). ",
                  s$n_removed, s$pct_removed),
          if (any_flip) "Warning: at least one coefficient sign changed -- investigate extreme events carefully."
          else "All coefficient signs remain unchanged, confirming model stability.")
    })
    
    output$sens_tbl <- renderTable({
      s <- res()$sens
      req(!is.null(s$table))
      out <- s$table
      for (col in c("p-value (Full)", "p-value (Refit)")) {
        out[[col]] <- fmt_pval(out[[col]])
      }
      out
    }, digits = 4, na = "\u2014", striped = TRUE, bordered = TRUE, width = "100%")
    
    list(
      fit_res = reactive(res()$fit_res),
      diag_df = reactive(res()$fit_res$diag_df)
    )
  })
}