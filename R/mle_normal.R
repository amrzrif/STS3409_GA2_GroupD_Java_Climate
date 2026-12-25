# ==============================================================================
# R/mle_normal.R
# Normal Distribution MLE, Observed Fisher Information, and
# Wald vs. Profile Likelihood Confidence Intervals
#
# Variable: Atmospheric Specific Humidity (qair_g_kg)
# Author: Qiu Tianshuo (Member 1)
# Returns: params, loglik, score, fisher_info, se, wald_ci, profile_ci, ll_func
# ==============================================================================

library(stats4)

fit_mle_normal <- function(x, conf_level = 0.95, ci = TRUE) {
  
  # 1. Input checks and missing-value removal
  if (!is.numeric(x)) {
    stop("Input 'x' must be a numeric vector.")
  }
  x <- na.omit(x)
  x <- x[is.finite(x)]
  n <- length(x)

  if (n < 3) {
    stop("At least 3 finite observations are required.")
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1 ||
      conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single number between 0 and 1.")
  }
  if (sd(x) == 0) {
    stop("Input data have zero variance; Normal MLE cannot be fitted.")
  }

  # 2. Log-likelihood function (for likelihood surface plotting) and NLL (for optim)
  ll_func <- function(theta) {
    mu    <- unname(theta[1])
    sigma <- unname(theta[2])
    if (sigma <= 0) return(-Inf)
    sum(dnorm(x, mean = mu, sd = sigma, log = TRUE))
  }

  nll_normal <- function(par, data) {
    mu    <- par[1]
    sigma <- par[2]
    if (sigma <= 0) return(Inf)
    -sum(dnorm(data, mean = mu, sd = sigma, log = TRUE))
  }

  # 3. Numerical MLE via optim() with BFGS and Hessian
  init_par <- c(mu = mean(x), sigma = sd(x))
  opt <- optim(
    par     = init_par,
    fn      = nll_normal,
    data    = x,
    method  = "BFGS",
    hessian = TRUE,
    control = list(reltol = 1e-12)
  )

  if (opt$convergence != 0) {
    warning(paste("optim() did not converge. Code:", opt$convergence))
  }

  mu_hat    <- unname(opt$par[1])
  sigma_hat <- unname(opt$par[2])
  params    <- c(mu = mu_hat, sigma = sigma_hat)
  max_ll    <- ll_func(params)

  # 4. Score function evaluated at the MLE (roots should be close to 0)
  score_mu    <- sum(x - mu_hat) / (sigma_hat^2)
  score_sigma <- -n / sigma_hat + sum((x - mu_hat)^2) / (sigma_hat^3)
  score       <- c(d_mu = score_mu, d_sigma = score_sigma)

  # 5. Observed Fisher Information Matrix and Standard Errors
  fisher_info <- opt$hessian
  rownames(fisher_info) <- colnames(fisher_info) <- c("mu", "sigma")

  if (abs(det(fisher_info)) < 1e-12) {
    stop("Observed Fisher Information matrix cannot be inverted.")
  }
  var_cov <- solve(fisher_info)
  se      <- sqrt(diag(var_cov))
  names(se) <- c("mu", "sigma")

  # 6. Symmetric Wald Confidence Intervals
  z_crit  <- qnorm(1 - (1 - conf_level) / 2)
  wald_ci <- cbind(
    lower = params - z_crit * se,
    upper = params + z_crit * se
  )
  rownames(wald_ci) <- c("mu", "sigma")

  # 7. Profile Likelihood Confidence Intervals using stats4
  nm <- c("mu", "sigma")
  if (ci) {
    profile_ci <- profile_ci_matrix(function(u, v) ll_func(c(u, v)), params, se,
                                    c(-Inf, 0), max_ll, conf_level, nm)
  } else {
    profile_ci <- matrix(NA_real_, 2, 2, dimnames = list(nm, c("lower", "upper")))
  }

  # 8. Return standardized 8-field list
  list(
    params      = params,
    loglik      = max_ll,
    score       = score,
    fisher_info = fisher_info,
    se          = se,
    wald_ci     = wald_ci,
    profile_ci  = profile_ci,
    ll_func     = ll_func
  )
}
