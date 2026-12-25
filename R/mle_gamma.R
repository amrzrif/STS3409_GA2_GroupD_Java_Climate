# ==============================================================================
# R/mle_gamma.R
# Gamma Distribution MLE, Observed Fisher Information, and
# Wald vs. Profile Likelihood Confidence Intervals
#
# Variable: Evapotranspiration (evap_mm_day)
# Author: Chow (Member 2)
# Returns: params, loglik, score, fisher_info, se, wald_ci, profile_ci, ll_func
# ==============================================================================

library(stats4)

fit_mle_gamma <- function(x, conf_level = 0.95, ci = TRUE) {
  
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
  if ((mean(x)^2/mean((x - mean(x))^2))<=0| (mean(x)/mean((x - mean(x))^2))<=0) {
    stop("Input data have alpha or beta smaller than 0; Gamma MLE cannot be fitted.")
  }
  
  # 2. Log-likelihood function (for likelihood surface plotting) and NLL (for optim)
  ll_func_gamma <- function(theta) {
    alpha <- unname(theta[1])
    beta <- unname(theta[2])
    if (alpha <= 0||beta <= 0) return(-Inf)
    sum(dgamma(x, shape = alpha, rate = beta, log = TRUE))
  }
  
  nll_gamma <- function(par, data) {
    alpha <- par[1]
    beta <- par[2]
    if (alpha <= 0||beta <= 0) return(-Inf)
    -sum(dgamma(data, shape = alpha, rate = beta, log = TRUE))
  }
  
  # 3. Numerical MLE via optim() with BFGS and Hessian
  init_par <- c(alpha = (mean(x)^2/mean((x - mean(x))^2)), beta = (mean(x)/mean((x - mean(x))^2)))
  opt <- optim(
    par     = init_par,
    fn      = nll_gamma,
    data    = x,
    method  = "BFGS",
    hessian = TRUE,
    control = list(reltol = 1e-12)
  )
  
  if (opt$convergence != 0) {
    warning(paste("optim() did not converge. Code:", opt$convergence))
  }
  
  alpha_hat <- unname(opt$par[1])
  beta_hat <- unname(opt$par[2])
  params  <- c(alpha = alpha_hat, bata = beta_hat)
  max_ll    <- ll_func_gamma(params)
  
  # 4. Score function evaluated at the MLE (roots should be close to 0)
  score_alpha <- n*log(beta_hat)-n*digamma(alpha_hat)+sum(log(x))
  score_beta  <- n*alpha_hat/beta_hat - sum(x)
  score       <- c(d_alpha = score_alpha, d_beta = score_beta)
  
  # 5. Observed Fisher Information Matrix and Standard Errors
  fisher_info <- opt$hessian
  rownames(fisher_info) <- colnames(fisher_info) <- c("alpha", "beta")
  
  if (abs(det(fisher_info)) < 1e-12) {
    stop("Observed Fisher Information matrix cannot be inverted.")
  }
  var_cov <- solve(fisher_info)
  se      <- sqrt(diag(var_cov))
  names(se) <- c("alpha", "beta")
  
  # 6. Symmetric Wald Confidence Intervals
  z_crit  <- qnorm(1 - (1 - conf_level) / 2)
  wald_ci <- cbind(
    lower = params - z_crit * se,
    upper = params + z_crit * se
  )
  rownames(wald_ci) <- c("alpha", "beta")
  
  # 7. Profile Likelihood Confidence Intervals using stats4
  nm <- c("alpha", "beta")
  if (ci) {
    profile_ci <- profile_ci_matrix(function(u, v) ll_func_gamma(c(u, v)), params, se,
                                    c(0, 0), max_ll, conf_level, nm)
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
    ll_func     = ll_func_gamma
  )
}
