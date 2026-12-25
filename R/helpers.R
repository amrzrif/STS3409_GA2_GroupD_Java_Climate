# ==============================================================================
# R/helpers.R  --  shared constants, data subsetting, profile-likelihood tools and
# the adapter that turns fit_mle_<dist>() into the "mle_fit" object used by the
# MLE-engine module (mle_engine.R) and the surface/diagnostics module (mod_eda_diag2.R).
# ==============================================================================

# ---- Constants shown in the UI ------------------------------------------------
VAR_INFO <- list(
  qair_g_kg   = list(label = "Specific humidity (g/kg)",     default_dist = "Normal"),
  evap_mm_day = list(label = "Evapotranspiration (mm/day)",  default_dist = "Gamma"),
  sw_rad_wm2  = list(label = "Shortwave radiation (W/m\u00b2)", default_dist = "Weibull")
)
VAR_CHOICES  <- setNames(names(VAR_INFO), vapply(VAR_INFO, `[[`, "", "label"))
DIST_CHOICES <- c("Normal", "Gamma", "Weibull")
MODE_CHOICES <- c("Monsoon season (daily values)" = "season",
                  "Annual maxima (one value per year)" = "annmax",
                  "Annual minima (one value per year)" = "annmin",
                  "All daily data (not i.i.d. - for comparison only)" = "all")
SEASON_CHOICES <- c("Wet season (NW monsoon, Nov-Mar)" = "Wet",
                    "Dry season (SE monsoon, May-Sep)" = "Dry",
                    "Transition (Apr, Oct)"           = "Transition")
SEASON_FULL <- c(Wet = "Wet Season (NW Monsoon)", Dry = "Dry Season (SE Monsoon)",
                 Transition = "Transition")

subset_label <- function(mode, season = "Wet") {
  switch(mode,
    all    = "all daily data, 1964-2014",
    season = paste0(names(SEASON_CHOICES)[SEASON_CHOICES == season], ", daily values"),
    annmax = "annual maxima, 1964-2014",
    annmin = "annual minima, 1964-2014",
    mode)
}

# ---- Data subsetting: returns data.frame(date, x) in time order ----------------
get_series <- function(dat, var, mode, season = "Wet") {
  d <- dat[order(dat$date), ]
  d <- d[is.finite(d[[var]]), ]
  by_year <- function(pick) {
    out <- lapply(split(d, d$year), function(s) {
      i <- pick(s[[var]]); data.frame(date = s$date[i], x = s[[var]][i])
    })
    do.call(rbind, unname(out))
  }
  switch(mode,
    all    = data.frame(date = d$date, x = d[[var]]),
    season = { s <- d[as.character(d$season) == SEASON_FULL[[season]], ]
               data.frame(date = s$date, x = s[[var]]) },
    annmax = by_year(which.max),
    annmin = by_year(which.min),
    stop("Unknown data mode: ", mode))
}

# ---- Profile likelihood (own implementation: robust, no stats4 call-eval issues) ----
make_profile_fn <- function(ll2, p, se, lb, i) {
  j <- 3 - i
  lo_j <- p[[j]] - 15 * se[[j]]
  if (is.finite(lb[j])) lo_j <- max(lo_j, lb[j] + 1e-6 * abs(p[[j]]))
  hi_j <- p[[j]] + 15 * se[[j]]
  one <- function(t) {
    f <- function(o) if (i == 1) ll2(t, o) else ll2(o, t)
    v <- tryCatch(optimize(f, c(lo_j, hi_j), maximum = TRUE, tol = 1e-4 * se[[j]])$objective,
                  error = function(e) NA_real_)
    if (!is.finite(v)) NA_real_ else v
  }
  function(th) vapply(th, one, numeric(1))
}

# Profile-likelihood CI: all theta with  lp(theta) >= loglik - qchisq(level, 1) / 2
profile_ci_one <- function(pf, p, se, lb, ll_hat, level) {
  cut <- ll_hat - 0.5 * qchisq(level, 1)
  g <- function(t) pf(t) - cut
  side <- function(dir) {
    for (k in 1:120) {
      t <- p + dir * k * 0.5 * se
      if (dir < 0 && is.finite(lb) && t <= lb) {
        t <- lb + 1e-6 * abs(p)
        gt <- g(t)
        if (is.finite(gt) && gt > 0) return(lb)   # likelihood never drops below the cut-off: bounded by support
        if (!is.finite(gt)) return(NA_real_)
      } else gt <- g(t)
      if (!is.finite(gt)) return(NA_real_)
      if (gt < 0) {
        return(tryCatch(uniroot(g, sort(c(p, t)), tol = 1e-8 * max(1, abs(p)))$root,
                        error = function(e) NA_real_))
      }
    }
    NA_real_
  }
  c(lower = side(-1), upper = side(1))
}

profile_ci_matrix <- function(ll2, p, se, lb, ll_hat, level, names) {
  m <- t(vapply(1:2, function(i)
    profile_ci_one(make_profile_fn(ll2, p, se, lb, i), p[[i]], se[[i]], lb[i], ll_hat, level),
    numeric(2)))
  dimnames(m) <- list(names, c("lower", "upper")); m
}

# ---- Closed-form / 1-D score roots (cross-check for optim) ------------------------
root_normal <- function(x) c(mean(x), sqrt(mean((x - mean(x))^2)))
root_gamma <- function(x) {
  s <- log(mean(x)) - mean(log(x))
  a <- uniroot(function(a) log(a) - digamma(a) - s, c(1e-4, 1e6), tol = 1e-12)$root
  c(a, a / mean(x))
}
root_weibull <- function(x) {
  cx <- max(x); z <- x / cx
  g <- function(k) { zk <- z^k; sum(zk * log(z)) / sum(zk) - 1 / k - mean(log(z)) }
  k <- uniroot(g, c(0.01, 1000), tol = 1e-12)$root
  c(k, cx * mean(z^k)^(1 / k))
}

# ---- Distribution specifications ----------------------------------------------
DIST_SPEC <- list(
  Normal = list(
    fit = function(x, level, ci) fit_mle_normal(x, level, ci),
    par_labels = c("\u03bc (mean)", "\u03c3 (sd)"), par_names = c("\u03bc", "\u03c3"),
    lb = c(-Inf, 0), root = root_normal,
    cdf = function(q, p) pnorm(q, p[[1]], p[[2]]), qf = function(u, p) qnorm(u, p[[1]], p[[2]])),
  Gamma = list(
    fit = function(x, level, ci) fit_mle_gamma(x, level, ci),
    par_labels = c("\u03b1 (shape)", "\u03b2 (rate)"), par_names = c("\u03b1", "\u03b2"),
    lb = c(0, 0), root = root_gamma,
    cdf = function(q, p) pgamma(q, shape = p[[1]], rate = p[[2]]),
    qf  = function(u, p) qgamma(u, shape = p[[1]], rate = p[[2]])),
  Weibull = list(
    fit = function(x, level, ci) fit_mle_weibull(x, level, ci),
    par_labels = c("k (shape)", "\u03bb (scale)"), par_names = c("k", "\u03bb"),
    lb = c(0, 0), root = root_weibull,
    cdf = function(q, p) pweibull(q, shape = p[[1]], scale = p[[2]]),
    qf  = function(u, p) qweibull(u, shape = p[[1]], scale = p[[2]]))
)

# ---- Adapter: fit_mle_<dist>() -> "mle_fit" object ---------------------------------
build_fit <- function(dist, x, level = 0.95, ci = TRUE) {
  sp <- DIST_SPEC[[dist]]
  if (is.null(sp)) stop("Unsupported distribution: ", dist)
  x <- x[is.finite(x)]; n <- length(x)
  core <- sp$fit(x, level, ci)
  p <- core$params; se <- core$se
  ll1 <- core$ll_func                       # keep the original one-argument log-likelihood
  ll2 <- function(u, v) ll1(c(u, v))

  vc <- solve(core$fisher_info); vc <- (vc + t(vc)) / 2
  dimnames(vc) <- list(sp$par_labels, sp$par_labels)

  prof_fns <- lapply(1:2, function(i) make_profile_fn(ll2, p, se, sp$lb, i))
  par_p <- unname(p)
  meta <- list(
    dist = dist, n = n, level = level,
    par_labels = sp$par_labels, par_names = sp$par_names, lb = sp$lb,
    vcov = vc, profile_fns = prof_fns,
    cdf = function(q) sp$cdf(q, par_p), qf = function(u) sp$qf(u, par_p),
    aic = -2 * core$loglik + 4, bic = -2 * core$loglik + 2 * log(n),
    optim_par = par_p,
    root_par = tryCatch(sp$root(x), error = function(e) NULL)
  )
  core$ll_func <- ll2     # two-argument form for the surface plots
  attr(core, "meta") <- meta
  core
}

get_mle_fn <- function(dist) {
  force(dist)
  function(x, level = 0.95, ci = TRUE) build_fit(dist, x, level, ci)
}

# ==============================================================================
# UI helpers (layout + plain-language guidance)
# ==============================================================================
# Collapsible "how to use this tab" box (open by default)
guide_box <- function(title, ..., open = TRUE) {
  tags$details(class = "guide-box", open = if (open) NA else NULL,
               tags$summary(icon("circle-question"), " ", title), div(class = "guide-body", ...))
}
# Simple titled card
card_box <- function(title, ..., class = "") {
  div(class = paste("card mb-3", class), div(class = "card-header fw-semibold", title), div(class = "card-body", ...))
}

# Climatological / modelling rationale shown next to the variable choice
VAR_WHY <- list(
  qair_g_kg = paste("Specific humidity changes smoothly and varies little around its seasonal mean, so within one",
                    "monsoon season its daily values are roughly symmetric. The Normal distribution is a natural first model;",
                    "annual maxima/minima of such smooth averages also tend to look bell-shaped."),
  evap_mm_day = paste("Evapotranspiration is strictly positive and right-skewed (a few very high-energy, well-watered days).",
                      "The Gamma distribution is a flexible positive, right-skewed model, which is why it is the usual choice for",
                      "non-negative climate quantities such as rainfall amounts."),
  sw_rad_wm2 = paste("Surface solar radiation is positive and bounded above by clear-sky insolation, which motivates a Weibull",
                     "candidate. However, daily Java radiation is mildly right-skewed (skewness about +0.4), and a Weibull with k > 3.6",
                     "is left-skewed, so the fit is expected to be poor for daily and seasonal data. It is best supported for annual minima.")
)
DIST_WHAT <- c(
  Normal  = "Normal: symmetric bell curve, parameters mean (mu) and spread (sigma).",
  Gamma   = "Gamma: positive and right-skewed, parameters shape (alpha) and rate (beta).",
  Weibull = "Weibull: positive; shape k controls skewness (k > 3.6 gives left-skew), scale lambda sets the typical size."
)
MODE_HINT <- c(
  season = "Daily values inside one monsoon season. Removes the big wet/dry swing, but days are still autocorrelated, so the standard errors are optimistic (Tab 4 shows the effective sample size).",
  annmax = "One value per year (n = 51). Years are less dependent than days, but not fully independent: check the effective sample size in Tab 4. With small n the Wald and profile intervals can differ.",
  annmin = "One value per year (n = 51). Years are less dependent than days, but not fully independent: check the effective sample size in Tab 4. With small n the Wald and profile intervals can differ.",
  all    = "All 18,627 days pooled. This mixes seasons and violates the i.i.d. assumption; use it only to see how misleading naive fitting can be."
)
