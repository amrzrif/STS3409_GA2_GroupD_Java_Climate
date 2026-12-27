# ==============================================================================
# R/glm_engine.R -- GLM fitting engine, family comparison, sensitivity check,
# and publication-ready diagnostic plots (Tab 6: GLM)
# Strictly aligned with STS3409 Chapters 2-8 & GA2 rubric (base stats, MASS,
# ggplot2, plotly only)
# ==============================================================================

# ---- Fallback labels if sourced standalone outside Shiny ---------------------
GLM_VAR_LABELS <- c(
  qair_g_kg    = "Specific humidity (g/kg)",
  evap_mm_day  = "Evapotranspiration (mm/day)",
  sw_rad_wm2   = "Shortwave radiation (W/m\u00b2)",
  extreme_days = "Annual extreme-event days (count)"
)

glm_var_label <- function(v) {
  if (exists("VAR_INFO", inherits = TRUE) && v %in% names(VAR_INFO)) {
    return(VAR_INFO[[v]]$label)
  }
  unname(GLM_VAR_LABELS[v] %||% v)
}

GLM_MODE_CHOICES <- c(
  "Daily records (full n = 18,627)"               = "daily",
  "Monthly means (reduces daily autocorrelation)" = "monthly",
  "Annual means (n = 51 years)"                   = "annual_mean",
  "Annual extreme-event days (count, n = 51)"     = "annual_count"
)

GLM_FAMILY_CONT <- c(
  "Gamma (log link) -- positive, right-skewed"          = "gamma_log",
  "Gamma (inverse link) -- canonical Gamma link"        = "gamma_inverse",
  "Gamma (identity link) -- additive positive scale"    = "gamma_identity",
  "Gaussian (identity link) -- classical linear/ANCOVA" = "gaussian_identity",
  "Gaussian (log link) -- multiplicative normal"        = "gaussian_log"
)

GLM_FAMILY_COUNT <- c(
  "Poisson (log link) -- standard count GLM"               = "poisson_log",
  "Negative Binomial (log link) -- handles overdispersion" = "negbin_log"
)

GLM_FAMILY_META <- list(
  gaussian_identity = list(
    label = "Gaussian (identity)", family_name = "Gaussian", link = "identity",
    test = "F", is_log = FALSE, is_count = FALSE,
    why = "Assumes symmetric, approximately normal errors with constant variance. Best suited to near-symmetric specific humidity (qair_g_kg), where effects are additive on the original measurement scale.",
    eq  = "$$E(Y_i \\mid \\mathbf{x}_i) = \\mu_i = \\beta_0 + \\sum_{j=1}^{p} \\beta_j x_{ij}, \\qquad Y_i \\sim N(\\mu_i, \\sigma^2)$$"
  ),
  gaussian_log = list(
    label = "Gaussian (log)", family_name = "Gaussian", link = "log",
    test = "F", is_log = TRUE, is_count = FALSE,
    why = "Keeps normal constant-variance errors while enforcing positive fitted means and multiplicative predictor effects via a log link; useful as a bridge to compare against Gamma (log).",
    eq  = "$$\\ln(\\mu_i) = \\beta_0 + \\sum_{j=1}^{p} \\beta_j x_{ij}, \\qquad \\mu_i = \\exp(\\eta_i), \\quad Y_i \\sim N(\\mu_i, \\sigma^2)$$"
  ),
  gamma_log = list(
    label = "Gamma (log)", family_name = "Gamma", link = "log",
    test = "F", is_log = TRUE, is_count = FALSE,
    why = "Strictly positive and right-skewed with variance proportional to the squared mean (Var(Y) = phi * mu^2). Supported by Assignment 1 AIC results for evapotranspiration and daily shortwave radiation; the log link guarantees mu > 0 and gives percentage-change interpretations via exp(beta).",
    eq  = "$$\\ln(\\mu_i) = \\beta_0 + \\sum_{j=1}^{p} \\beta_j x_{ij}, \\qquad \\mathrm{Var}(Y_i) = \\phi \\mu_i^2, \\quad Y_i \\sim \\mathrm{Gamma}$$"
  ),
  gamma_inverse = list(
    label = "Gamma (inverse)", family_name = "Gamma", link = "inverse",
    test = "F", is_log = FALSE, is_count = FALSE,
    why = "Canonical link for the Gamma family (1 / mu = X beta). Included to test sensitivity to link choice; unlike the log link, linear predictors must stay strictly positive.",
    eq  = "$$\\frac{1}{\\mu_i} = \\beta_0 + \\sum_{j=1}^{p} \\beta_j x_{ij}, \\qquad \\mathrm{Var}(Y_i) = \\phi \\mu_i^2, \\quad Y_i \\sim \\mathrm{Gamma}$$"
  ),
  gamma_identity = list(
    label = "Gamma (identity)", family_name = "Gamma", link = "identity",
    test = "F", is_log = FALSE, is_count = FALSE,
    why = "Combines Gamma mean-variance scaling with directly additive effects on the original response units. Useful when checking whether non-linearity comes from the link or the variance function.",
    eq  = "$$\\mu_i = \\beta_0 + \\sum_{j=1}^{p} \\beta_j x_{ij}, \\qquad \\mathrm{Var}(Y_i) = \\phi \\mu_i^2, \\quad Y_i \\sim \\mathrm{Gamma}$$"
  ),
  poisson_log = list(
    label = "Poisson (log)", family_name = "Poisson", link = "log",
    test = "Chisq", is_log = TRUE, is_count = TRUE,
    why = "Standard log-linear GLM for non-negative annual counts of extreme climate days, assuming Var(Y) = mu. Always inspect Residual Deviance / df: values well above 1 indicate overdispersion.",
    eq  = "$$\\ln(\\lambda_i) = \\beta_0 + \\sum_{j=1}^{p} \\beta_j x_{ij}, \\qquad Y_i \\sim \\mathrm{Poisson}(\\lambda_i)$$"
  ),
  negbin_log = list(
    label = "Negative Binomial (log)", family_name = "Negative Binomial", link = "log",
    test = "Chisq", is_log = TRUE, is_count = TRUE,
    why = "Extends the Poisson log-linear model with an extra dispersion parameter theta (Var(Y) = mu + mu^2 / theta), appropriate when extreme-event days cluster in strong El Nino / monsoon anomaly years.",
    eq  = "$$\\ln(\\mu_i) = \\beta_0 + \\sum_{j=1}^{p} \\beta_j x_{ij}, \\qquad \\mathrm{Var}(Y_i) = \\mu_i + \\frac{\\mu_i^2}{\\theta}$$"
  )
)

glm_default_family <- function(response, mode) {
  if (identical(mode, "annual_count")) return("poisson_log")
  if (identical(response, "qair_g_kg")) return("gaussian_identity")
  "gamma_log"
}

glm_predictor_labels <- c(
  year_c      = "Time trend (year_c = year - 1964)",
  season      = "Monsoon season (factor: Dry ref.)",
  qair_g_kg   = "Specific humidity (g/kg)",
  evap_mm_day = "Evapotranspiration (mm/day)",
  sw_rad_wm2  = "Shortwave radiation (W/m\u00b2)"
)

# ---- 1. Data preparation by time scale ---------------------------------------
prepare_glm_data <- function(dat, mode = c("daily", "monthly", "annual_mean", "annual_count"),
                             response = "evap_mm_day",
                             extreme_dir = c("upper", "lower"),
                             extreme_prob = 0.95) {
  mode <- match.arg(mode)
  extreme_dir <- match.arg(extreme_dir)
  
  d <- dat
  d$date <- as.Date(d$date)
  if (!"year" %in% names(d))  d$year  <- as.integer(format(d$date, "%Y"))
  if (!"month" %in% names(d)) d$month <- as.integer(format(d$date, "%m"))
  d <- d[order(d$date), ]
  
  keep_cols <- c("date", "year", "month", "season", "qair_g_kg", "evap_mm_day", "sw_rad_wm2")
  d <- d[complete.cases(d[, intersect(keep_cols, names(d))]), ]
  
  base_year <- min(d$year, na.rm = TRUE)
  season_levels <- c("Dry Season (SE Monsoon)", "Transition", "Wet Season (NW Monsoon)")
  s_chr <- trimws(as.character(d$season))
  if (all(unique(s_chr) %in% season_levels)) {
    d$season <- factor(s_chr, levels = season_levels)
  } else {
    d$season <- factor(s_chr)
  }
  d$year_c <- d$year - base_year
  
  if (mode == "daily") {
    return(list(data = d, response_col = response, base_year = base_year,
                threshold_val = NA_real_, mode = mode))
  }
  
  if (mode == "monthly") {
    agg <- aggregate(cbind(qair_g_kg, evap_mm_day, sw_rad_wm2) ~ year + month + season,
                     data = d, FUN = mean)
    agg$date   <- as.Date(sprintf("%04d-%02d-15", agg$year, agg$month))
    agg$year_c <- agg$year - base_year
    agg$season <- factor(as.character(agg$season), levels = levels(d$season))
    agg <- agg[order(agg$date), ]
    rownames(agg) <- NULL
    return(list(data = agg, response_col = response, base_year = base_year,
                threshold_val = NA_real_, mode = mode))
  }
  
  if (mode == "annual_mean") {
    agg <- aggregate(cbind(qair_g_kg, evap_mm_day, sw_rad_wm2) ~ year,
                     data = d, FUN = mean)
    agg$date   <- as.Date(sprintf("%04d-07-01", agg$year))
    agg$year_c <- agg$year - base_year
    agg$season <- factor("Annual")
    agg <- agg[order(agg$year), ]
    rownames(agg) <- NULL
    return(list(data = agg, response_col = response, base_year = base_year,
                threshold_val = NA_real_, mode = mode))
  }
  
  # mode == "annual_count": count extreme days per year for chosen climate variable
  x_all <- d[[response]]
  q_prob <- if (extreme_dir == "upper") extreme_prob else (1 - extreme_prob)
  thresh <- as.numeric(quantile(x_all, probs = q_prob, na.rm = TRUE))
  d$is_extreme <- if (extreme_dir == "upper") as.integer(x_all >= thresh) else as.integer(x_all <= thresh)
  
  cnt <- aggregate(is_extreme ~ year, data = d, FUN = sum)
  names(cnt)[2] <- "extreme_days"
  means <- aggregate(cbind(qair_g_kg, evap_mm_day, sw_rad_wm2) ~ year, data = d, FUN = mean)
  agg <- merge(cnt, means, by = "year", sort = TRUE)
  agg$date   <- as.Date(sprintf("%04d-07-01", agg$year))
  agg$year_c <- agg$year - base_year
  agg$season <- factor("Annual")
  rownames(agg) <- NULL
  
  list(data = agg, response_col = "extreme_days", base_year = base_year,
       threshold_val = thresh, extreme_var = response,
       extreme_dir = extreme_dir, extreme_prob = extreme_prob, mode = mode)
}

# ---- 2. Internal GLM fitter with safe starting-value fallback ----------------
fit_single_glm_raw <- function(form, df, family_key, response_col) {
  y <- df[[response_col]]
  
  if (family_key == "negbin_log") {
    if (!requireNamespace("MASS", quietly = TRUE)) {
      stop("Package 'MASS' is required for Negative Binomial GLM.")
    }
    return(suppressWarnings(MASS::glm.nb(form, data = df, model = TRUE)))
  }
  
  fam <- switch(family_key,
                gaussian_identity = gaussian(link = "identity"),
                gaussian_log      = gaussian(link = "log"),
                gamma_log         = Gamma(link = "log"),
                gamma_inverse     = Gamma(link = "inverse"),
                gamma_identity    = Gamma(link = "identity"),
                poisson_log       = poisson(link = "log"),
                stop("Unsupported GLM family key: ", family_key)
  )
  
  tryCatch(
    suppressWarnings(glm(form, data = df, family = fam, model = TRUE,
                         control = glm.control(maxit = 100))),
    error = function(e) {
      mu0 <- rep(max(mean(y, na.rm = TRUE), 1e-3), nrow(df))
      suppressWarnings(glm(form, data = df, family = fam, mustart = mu0, model = TRUE,
                           control = glm.control(maxit = 100)))
    }
  )
}

# ---- 3. Full GLM fit + diagnostics + autocorrelation summary -----------------
fit_glm_model <- function(prep, predictors, family_key,
                          include_interaction = FALSE, conf_level = 0.95) {
  df <- prep$data
  y_col <- prep$response_col
  meta <- GLM_FAMILY_META[[family_key]]
  if (is.null(meta)) stop("Unknown GLM family: ", family_key)
  
  # Guard predictors against target leakage & invalid season in annual modes
  predictors <- setdiff(predictors, y_col)
  if (identical(prep$mode, "annual_count") && !is.null(prep$extreme_var)) {
    predictors <- setdiff(predictors, prep$extreme_var)
  }
  if (prep$mode %in% c("annual_mean", "annual_count")) {
    predictors <- setdiff(predictors, "season")
    include_interaction <- FALSE
  }
  if (length(predictors) == 0) {
    stop("Please select at least one valid predictor variable.")
  }
  
  # Support validation
  y <- df[[y_col]]
  if (meta$family_name == "Gamma" && any(y <= 0, na.rm = TRUE)) {
    stop("Gamma GLM requires strictly positive response values (Y > 0).")
  }
  if (meta$is_count && (any(y < 0, na.rm = TRUE) || any(abs(y - round(y)) > 1e-8))) {
    stop("Poisson / Negative Binomial GLM requires non-negative integer counts.")
  }
  
  rhs <- paste(predictors, collapse = " + ")
  if (isTRUE(include_interaction) && all(c("year_c", "season") %in% predictors)) {
    rhs <- paste(rhs, "year_c:season", sep = " + ")
  } else {
    include_interaction <- FALSE
  }
  form <- as.formula(paste(y_col, "~", rhs))
  
  fit <- fit_single_glm_raw(form, df, family_key, y_col)
  fit$call$formula <- form
  sm  <- summary(fit)
  
  # Coefficients & exact matching Wald CIs (t-interval for F-test families, z for Chisq)
  cm <- sm$coefficients
  rn <- rownames(cm)
  alpha <- 1 - conf_level
  crit <- if (meta$test == "F") {
    qt(1 - alpha / 2, df = max(fit$df.residual, 1))
  } else {
    qnorm(1 - alpha / 2)
  }
  ci_lo <- cm[, 1] - crit * cm[, 2]
  ci_hi <- cm[, 1] + crit * cm[, 2]
  
  stat_name <- if (meta$test == "F") "t value" else "z value"
  coef_tbl <- data.frame(
    Term      = rn,
    Estimate  = cm[, 1],
    Std_Error = cm[, 2],
    Statistic = cm[, 3],
    p_value   = cm[, 4],
    CI_Lower  = ci_lo,
    CI_Upper  = ci_hi,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  names(coef_tbl)[3:7] <- c("Std. Error", stat_name, "p-value",
                            sprintf("%.0f%% CI Low", conf_level * 100),
                            sprintf("%.0f%% CI High", conf_level * 100))
  if (isTRUE(meta$is_log)) {
    coef_tbl[["Exp(Est.)"]] <- exp(cm[, 1])
    pct_chg <- (exp(cm[, 1]) - 1) * 100
    pct_chg[rn == "(Intercept)"] <- NA_real_  # Intercept exp() is baseline mean, not % change
    coef_tbl[["% Change"]] <- pct_chg
  }
  
  # Analysis of Deviance table (Chapter 6: anova()) with safe fallback
  an_raw <- tryCatch(
    suppressWarnings(anova(fit, test = meta$test)),
    error = function(e) NULL
  )
  anova_tbl <- if (!is.null(an_raw)) {
    data.frame(Term = rownames(an_raw), as.data.frame(an_raw),
               check.names = FALSE, row.names = NULL)
  } else {
    data.frame(Term = "Sequential deviance test unavailable for this fit",
               check.names = FALSE, stringsAsFactors = FALSE)
  }
  
  # Diagnostics (Chapters 6 & 7)
  n <- nrow(df)
  p <- length(stats::na.omit(coef(fit)))
  fitted_v  <- as.numeric(fitted(fit))
  dev_res   <- as.numeric(residuals(fit, type = "deviance"))
  lev       <- as.numeric(hatvalues(fit))
  lev[!is.finite(lev)] <- 0
  
  std_res <- tryCatch(as.numeric(rstandard(fit, type = "deviance")),
                      error = function(e) dev_res / sqrt(pmax(1 - lev, 1e-6)))
  std_res[!is.finite(std_res)] <- NA_real_
  
  cooks_d <- tryCatch(as.numeric(cooks.distance(fit)), error = function(e) rep(NA_real_, n))
  cooks_d[!is.finite(cooks_d)] <- 0
  
  cooks_cut <- 4 / n
  lev_cut   <- 2 * p / n
  
  diag_df <- data.frame(
    obs_id             = seq_len(n),
    date               = df$date,
    year               = df$year,
    season             = as.character(df$season),
    observed           = y,
    fitted             = fitted_v,
    dev_resid          = dev_res,
    std_resid          = std_res,
    sqrt_abs_std_resid = sqrt(abs(std_res)),
    leverage           = lev,
    cooks_d            = cooks_d,
    influential        = cooks_d > cooks_cut,
    high_leverage      = lev > lev_cut,
    large_resid        = is.finite(std_res) & abs(std_res) > 2,
    stringsAsFactors   = FALSE
  )
  
  # Residual lag-1 autocorrelation & effective sample size (continuing GA1 rigor)
  r1 <- tryCatch(as.numeric(acf(dev_res, lag.max = 1, plot = FALSE, na.action = na.pass)$acf[2]),
                 error = function(e) NA_real_)
  n_eff <- if (is.finite(r1) && r1 > -0.99 && r1 < 0.99) {
    max(1, min(n, round(n * (1 - r1) / (1 + r1))))
  } else {
    n
  }
  
  # Goodness-of-fit & dispersion metrics
  null_dev  <- fit$null.deviance
  resid_dev <- fit$deviance
  df_resid  <- fit$df.residual
  pseudo_r2 <- if (is.finite(null_dev) && null_dev > 0) 1 - resid_dev / null_dev else NA_real_
  ll_val    <- tryCatch(as.numeric(logLik(fit)), error = function(e) NA_real_)
  disp      <- if (meta$is_count) resid_dev / max(df_resid, 1) else sm$dispersion
  
  metrics <- list(
    n = n, p = p,
    loglik         = ll_val,
    null_deviance  = null_dev,
    resid_deviance = resid_dev,
    df_residual    = df_resid,
    pseudo_r2      = pseudo_r2,
    aic            = AIC(fit),
    bic            = BIC(fit),
    dispersion     = disp,
    theta_nb       = if (family_key == "negbin_log") fit$theta else NA_real_,
    r1             = r1,
    n_eff          = n_eff,
    n_influential  = sum(diag_df$influential, na.rm = TRUE),
    max_cooks      = max(diag_df$cooks_d, na.rm = TRUE),
    converged      = isTRUE(fit$converged)
  )
  
  list(
    fit          = fit,
    formula      = form,
    formula_str  = paste(deparse(form), collapse = " "),
    family_key   = family_key,
    meta         = meta,
    prep         = prep,
    predictors   = predictors,
    interaction  = include_interaction,
    conf_level   = conf_level,
    coef_tbl     = coef_tbl,
    anova_tbl    = anova_tbl,
    diag_df      = diag_df,
    thresholds   = list(cooks_4n = cooks_cut, cooks_1 = 1, leverage_2pn = lev_cut, resid_cut = 2),
    metrics      = metrics
  )
}

# ---- 4. Compare all candidate model families on the same data & formula ------
compare_glm_families <- function(prep, predictors, include_interaction = FALSE) {
  cand <- if (identical(prep$mode, "annual_count")) {
    unname(GLM_FAMILY_COUNT)
  } else {
    unname(GLM_FAMILY_CONT)
  }
  
  rows <- lapply(cand, function(fk) {
    m <- GLM_FAMILY_META[[fk]]
    tryCatch({
      res <- fit_glm_model(prep, predictors, fk, include_interaction = include_interaction)
      data.frame(
        Family_Key        = fk,
        Model             = m$label,
        Converged         = ifelse(res$metrics$converged, "Yes", "No"),
        LogLik            = res$metrics$loglik,
        AIC               = res$metrics$aic,
        BIC               = res$metrics$bic,
        Residual_Deviance = res$metrics$resid_deviance,
        Deviance_Expl_Pct = res$metrics$pseudo_r2 * 100,
        Dispersion        = res$metrics$dispersion,
        Note              = "",
        stringsAsFactors  = FALSE
      )
    }, error = function(e) {
      data.frame(
        Family_Key        = fk,
        Model             = m$label,
        Converged         = "Failed",
        LogLik            = NA_real_,
        AIC               = NA_real_,
        BIC               = NA_real_,
        Residual_Deviance = NA_real_,
        Deviance_Expl_Pct = NA_real_,
        Dispersion        = NA_real_,
        Note              = conditionMessage(e),
        stringsAsFactors  = FALSE
      )
    })
  })
  
  out <- do.call(rbind, rows)
  ok <- is.finite(out$AIC)
  out$Delta_AIC <- NA_real_
  if (any(ok)) {
    min_aic <- min(out$AIC[ok])
    out$Delta_AIC[ok] <- out$AIC[ok] - min_aic
    out <- out[order(is.na(out$AIC), out$AIC), ]
  }
  rownames(out) <- NULL
  out
}

# ---- 5. Sensitivity Analysis: Refit without Cook's D > 4/n (Chapter 7) -------
run_glm_sensitivity <- function(fit_res) {
  keep <- !fit_res$diag_df$influential
  n_drop <- sum(!keep, na.rm = TRUE)
  if (n_drop == 0) {
    return(list(n_removed = 0, pct_removed = 0, table = NULL,
                msg = "No observations exceeded Cook's distance threshold 4/n."))
  }
  if (sum(keep) < fit_res$metrics$p + 5) {
    return(list(n_removed = n_drop, pct_removed = 100 * n_drop / nrow(fit_res$diag_df),
                table = NULL, msg = "Too few observations remain after removing influential points."))
  }
  
  prep_clean <- fit_res$prep
  prep_clean$data <- fit_res$prep$data[keep, , drop = FALSE]
  
  refit <- tryCatch(
    fit_glm_model(prep_clean, fit_res$predictors, fit_res$family_key,
                  include_interaction = fit_res$interaction,
                  conf_level = fit_res$conf_level),
    error = function(e) NULL
  )
  if (is.null(refit)) {
    return(list(n_removed = n_drop, pct_removed = 100 * n_drop / nrow(fit_res$diag_df),
                table = NULL, msg = "Refit failed to converge after removing influential observations."))
  }
  
  orig <- fit_res$coef_tbl[, c("Term", "Estimate", "p-value")]
  alt  <- refit$coef_tbl[, c("Term", "Estimate", "p-value")]
  mrg  <- merge(orig, alt, by = "Term", suffixes = c(" (Full)", " (Refit)"), sort = FALSE)
  mrg[["Rel. Change (%)"]] <- ifelse(
    abs(mrg[["Estimate (Full)"]]) > 1e-12,
    100 * (mrg[["Estimate (Refit)"]] - mrg[["Estimate (Full)"]]) / abs(mrg[["Estimate (Full)"]]),
    NA_real_
  )
  mrg[["Sign Changed?"]] <- ifelse(sign(mrg[["Estimate (Full)"]]) != sign(mrg[["Estimate (Refit)"]]), "Yes", "No")
  
  list(
    n_removed   = n_drop,
    pct_removed = 100 * n_drop / nrow(fit_res$diag_df),
    table       = mrg,
    aic_full    = fit_res$metrics$aic,
    aic_refit   = refit$metrics$aic,
    msg         = NULL
  )
}

# ---- 6. Chapter 8 Visualization Safeguard & Plot Helpers ---------------------
sample_diag_for_plotly <- function(diag_df, max_regular = 3500) {
  n <- nrow(diag_df)
  if (n <= max_regular + 500) {
    return(list(df = diag_df, sampled = FALSE, n_total = n))
  }
  # Keep ALL influential points (Chapter 8: never sample out rare events/outliers!)
  top_k <- order(diag_df$cooks_d, decreasing = TRUE)[seq_len(min(150, n))]
  must_keep <- unique(c(which(diag_df$influential), top_k))
  pool <- setdiff(seq_len(n), must_keep)
  set.seed(3409)
  picked <- if (length(pool) > max_regular) sample(pool, max_regular) else pool
  idx <- sort(c(must_keep, picked))
  list(df = diag_df[idx, , drop = FALSE], sampled = TRUE, n_total = n)
}

binned_trend_df <- function(x, y, n_bins = 24) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 12 || length(unique(x)) < 3) {
    return(data.frame(x = numeric(0), y = numeric(0)))
  }
  brks <- unique(quantile(x, probs = seq(0, 1, length.out = min(n_bins + 1, length(unique(x)) + 1))))
  if (length(brks) < 3) return(data.frame(x = numeric(0), y = numeric(0)))
  grp <- cut(x, breaks = brks, include.lowest = TRUE)
  out <- data.frame(x = as.numeric(tapply(x, grp, mean)),
                    y = as.numeric(tapply(y, grp, mean)))
  out[is.finite(out$x) & is.finite(out$y), , drop = FALSE]
}

# Consistent status factor across ALL diagnostic plots (Regular = deep indigo, Influential = amber-orange)
glm_status_factor <- function(is_infl) {
  factor(ifelse(is_infl, "Influential (Cook's D > 4/n)", "Regular"),
         levels = c("Regular", "Influential (Cook's D > 4/n)"))
}

glm_theme <- function() {
  theme_minimal(base_size = 11.5) +
    theme(
      plot.title       = element_text(face = "bold", size = 12, color = "#0b3d6e"),
      plot.subtitle    = element_text(size = 9.5, color = "#5a6b7b"),
      panel.grid.minor = element_blank(),
      legend.position  = "bottom",
      legend.title     = element_text(face = "bold", size = 10)
    )
}

to_plotly_clean <- function(p, title_text, subtitle_text = NULL) {
  full_title <- if (!is.null(subtitle_text) && nzchar(subtitle_text)) {
    paste0(title_text, "<br><sup style='color:#5a6b7b'>", subtitle_text, "</sup>")
  } else {
    title_text
  }
  gp <- suppressWarnings(plotly::ggplotly(p, tooltip = "text"))
  plotly::layout(
    gp,
    title  = list(text = full_title, font = list(size = 13, color = "#0b3d6e")),
    legend = list(orientation = "h", x = 0, y = -0.22, title = list(text = "")),
    margin = list(t = 55, b = 70)
  )
}

# ---- 7. Publication-Ready Diagnostic Plots (ggplot2 + plotly) ----------------

# Plot A: Deviance Residuals vs Fitted
plot_glm_resid_fitted <- function(fit_res, interactive = TRUE) {
  sp <- sample_diag_for_plotly(fit_res$diag_df)
  d  <- sp$df[order(sp$df$influential), , drop = FALSE]
  d$status <- glm_status_factor(d$influential)
  d$tip <- sprintf("Date: %s<br>Season: %s<br>Fitted: %.4f<br>Dev. Resid: %.4f<br>Cook's D: %.5f",
                   d$date, d$season, d$fitted, d$dev_resid, d$cooks_d)
  tr <- binned_trend_df(fit_res$diag_df$fitted, fit_res$diag_df$dev_resid)
  sub <- if (sp$sampled) sprintf("Full fit on n = %s (display keeps all influential + 3,500 sample)",
                                 format(sp$n_total, big.mark = ",")) else NULL
  
  p <- ggplot(d, aes(x = fitted, y = dev_resid)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#444444", linewidth = 0.6) +
    geom_point(aes(color = status, text = tip), alpha = 0.65, size = 1.7) +
    scale_color_viridis_d(option = "plasma", begin = 0.12, end = 0.78, drop = FALSE, name = NULL) +
    labs(title = "Deviance Residuals vs. Fitted Values",
         subtitle = sub, x = "Fitted Values", y = "Deviance Residuals") +
    glm_theme()
  
  if (nrow(tr) >= 3) {
    p <- p + geom_line(data = tr, aes(x = x, y = y), inherit.aes = FALSE,
                       color = "#009E73", linewidth = 0.95)
  }
  if (interactive) return(to_plotly_clean(p, "Deviance Residuals vs. Fitted Values", sub))
  p
}

# Plot B: Normal Q-Q Plot of Standardized Deviance Residuals (Ch 7 slide 45)
plot_glm_qq <- function(fit_res, interactive = TRUE) {
  d_all <- fit_res$diag_df[is.finite(fit_res$diag_df$std_resid), , drop = FALSE]
  if (nrow(d_all) < 3) {
    p <- ggplot() + annotate("text", x = 0, y = 0, label = "Insufficient finite residuals for Q-Q plot") + theme_void()
    return(if (interactive) plotly::ggplotly(p) else p)
  }
  
  qq <- qqnorm(d_all$std_resid, plot.it = FALSE)
  d_all$theoretical <- qq$x
  d_all$sample_q    <- qq$y
  
  qy  <- quantile(d_all$std_resid, c(0.25, 0.75), na.rm = TRUE)
  qx  <- qnorm(c(0.25, 0.75))
  slp <- diff(qy) / diff(qx)
  icp <- qy[1] - slp * qx[1]
  
  sp <- sample_diag_for_plotly(d_all)
  d  <- sp$df[order(sp$df$influential), , drop = FALSE]
  d$status <- glm_status_factor(d$influential)
  d$tip <- sprintf("Date: %s<br>Theoretical Q: %.3f<br>Std. Dev. Resid: %.3f<br>Cook's D: %.5f",
                   d$date, d$theoretical, d$sample_q, d$cooks_d)
  
  p <- ggplot(d, aes(x = theoretical, y = sample_q)) +
    geom_abline(slope = slp, intercept = icp, linetype = "dashed", color = "#009E73", linewidth = 0.85) +
    geom_point(aes(color = status, text = tip), alpha = 0.65, size = 1.7) +
    scale_color_viridis_d(option = "plasma", begin = 0.12, end = 0.78, drop = FALSE, name = NULL) +
    labs(title = "Normal Q-Q Plot (Std. Deviance Residuals)",
         x = "Theoretical Normal Quantiles", y = "Standardized Deviance Residuals") +
    glm_theme()
  
  if (interactive) return(to_plotly_clean(p, "Normal Q-Q Plot (Std. Deviance Residuals)"))
  p
}

# Plot C: Scale-Location Plot (Homoscedasticity / Variance Check, Ch 6 slide 59)
plot_glm_scale_loc <- function(fit_res, interactive = TRUE) {
  d_all <- fit_res$diag_df[is.finite(fit_res$diag_df$sqrt_abs_std_resid), , drop = FALSE]
  sp <- sample_diag_for_plotly(d_all)
  d  <- sp$df[order(sp$df$influential), , drop = FALSE]
  d$status <- glm_status_factor(d$influential)
  d$tip <- sprintf("Date: %s<br>Fitted: %.4f<br>sqrt(|Std. Resid|): %.3f",
                   d$date, d$fitted, d$sqrt_abs_std_resid)
  tr <- binned_trend_df(d_all$fitted, d_all$sqrt_abs_std_resid)
  
  p <- ggplot(d, aes(x = fitted, y = sqrt_abs_std_resid)) +
    geom_point(aes(color = status, text = tip), alpha = 0.65, size = 1.7) +
    scale_color_viridis_d(option = "plasma", begin = 0.12, end = 0.78, drop = FALSE, name = NULL) +
    labs(title = "Scale-Location Plot",
         x = "Fitted Values", y = expression(sqrt("|Std. Deviance Residual|"))) +
    glm_theme()
  
  if (nrow(tr) >= 3) {
    p <- p + geom_line(data = tr, aes(x = x, y = y), inherit.aes = FALSE,
                       color = "#009E73", linewidth = 0.95)
  }
  if (interactive) {
    p <- p + ylab("sqrt(|Std. Deviance Residual|)")
    return(to_plotly_clean(p, "Scale-Location Plot"))
  }
  p
}

# Plot D: Cook's Distance Over Time (Ch 7 slides 34-35)
plot_glm_cooks <- function(fit_res, interactive = TRUE) {
  d_all  <- fit_res$diag_df
  cut_4n <- fit_res$thresholds$cooks_4n
  
  if (nrow(d_all) > 2500) {
    top_idx  <- order(d_all$cooks_d, decreasing = TRUE)[seq_len(min(600, nrow(d_all)))]
    keep_idx <- sort(unique(c(which(d_all$influential), top_idx)))
    d <- d_all[keep_idx, , drop = FALSE]
    sub <- sprintf("All %d influential (> 4/n = %.5f) + top peaks across %s records",
                   sum(d_all$influential), cut_4n, format(nrow(d_all), big.mark = ","))
  } else {
    d <- d_all
    sub <- sprintf("Threshold 4/n = %.5f (%d influential observations flagged)",
                   cut_4n, sum(d_all$influential))
  }
  
  d <- d[order(d$influential), , drop = FALSE]
  d$status <- glm_status_factor(d$influential)
  d$tip <- sprintf("Date: %s<br>Year: %d | %s<br>Observed: %.3f | Fitted: %.3f<br>Cook's D: %.6f",
                   d$date, d$year, d$season, d$observed, d$fitted, d$cooks_d)
  
  p <- ggplot(d, aes(x = date, y = cooks_d)) +
    geom_segment(aes(xend = date, y = 0, yend = cooks_d),
                 color = "#b8c4d0", alpha = 0.65, linewidth = 0.45) +
    geom_point(aes(color = status, text = tip), size = 1.9) +
    geom_hline(yintercept = cut_4n, linetype = "dashed", color = "#009E73", linewidth = 0.85) +
    scale_color_viridis_d(option = "plasma", begin = 0.12, end = 0.78, drop = FALSE, name = NULL) +
    labs(title = "Cook's Distance Over Time", subtitle = sub,
         x = "Date", y = "Cook's Distance") +
    glm_theme()
  
  if (interactive) return(to_plotly_clean(p, "Cook's Distance Over Time", sub))
  p
}

# Plot E: Leverage vs Standardized Residuals Influence Plot (Ch 7 slide 36)
plot_glm_influence <- function(fit_res, interactive = TRUE) {
  d_all <- fit_res$diag_df[is.finite(fit_res$diag_df$std_resid), , drop = FALSE]
  sp <- sample_diag_for_plotly(d_all)
  d  <- sp$df
  lev_cut <- fit_res$thresholds$leverage_2pn
  sub <- sprintf("Dashed thresholds: Leverage = 2p/n (%.5f), |Std. Resid| = 2; size ~ Cook's D", lev_cut)
  
  d$flag <- factor(
    ifelse(d$high_leverage & d$large_resid, "High Leverage & |Resid| > 2",
           ifelse(d$influential, "Influential (Cook's D > 4/n)", "Regular")),
    levels = c("Regular", "Influential (Cook's D > 4/n)", "High Leverage & |Resid| > 2")
  )
  d <- d[order(as.integer(d$flag)), , drop = FALSE]
  d$tip <- sprintf("Date: %s (%s)<br>Leverage: %.5f<br>Std. Resid: %.3f<br>Cook's D: %.6f",
                   d$date, d$season, d$leverage, d$std_resid, d$cooks_d)
  
  p <- ggplot(d, aes(x = leverage, y = std_resid)) +
    geom_hline(yintercept = c(-2, 2), linetype = "dashed", color = "#009E73", linewidth = 0.65) +
    geom_vline(xintercept = lev_cut, linetype = "dashed", color = "#009E73", linewidth = 0.65) +
    geom_point(aes(color = flag, size = cooks_d, text = tip), alpha = 0.72) +
    scale_color_viridis_d(option = "plasma", begin = 0.12, end = 0.82, drop = FALSE, name = NULL) +
    scale_size_continuous(range = c(1.5, 6), guide = "none") +
    labs(title = "Influence Plot: Leverage vs. Standardized Residuals",
         subtitle = sub, x = "Leverage (Hat Value)", y = "Standardized Deviance Residual") +
    glm_theme()
  
  if (interactive) return(to_plotly_clean(p, "Influence Plot: Leverage vs. Standardized Residuals", sub))
  p
}