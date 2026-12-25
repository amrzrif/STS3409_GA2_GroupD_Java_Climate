# ==============================================================================
# R/mle_weibull.R
# Weibull Distribution MLE, Observed Fisher Information, and
# Wald vs. Profile Likelihood Confidence Intervals
#
# Variable: Shortwave Radiation (sw_rad_wm2)
# Author: Amir (Member 3)
# Returns: params, loglik, score, fisher_info, se, wald_ci, profile_ci, ll_func
# ==============================================================================

library(stats4)

fit_mle_weibull <- function(x, conf_level = 0.95, ci = TRUE) {
  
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
  if (any(x <= 0)) {
    stop("Weibull requires strictly positive data.")
  }
  
  # 2. Log-likelihood function (for likelihood surface plotting) and NLL (for optim)
  #    l(k, lambda) = n ln k - n k ln lambda + (k - 1) sum ln x - sum (x / lambda)^k
  ll_func_weibull <- function(theta) {
    k      <- unname(theta[1])
    lambda <- unname(theta[2])
    if (k <= 0 || lambda <= 0) return(-Inf)
    sum(dweibull(x, shape = k, scale = lambda, log = TRUE))
  }
  
  nll_weibull <- function(par, data) {
    k      <- par[1]
    lambda <- par[2]
    if (k <= 0 || lambda <= 0) return(Inf)
    -sum(dweibull(data, shape = k, scale = lambda, log = TRUE))
  }
  
  # 3. Numerical MLE via optim() with BFGS and Hessian
  #    Starting values: moment approximation k0 ~ (sd/mean)^(-1.086)
  k0        <- (sd(x) / mean(x))^(-1.086)
  lambda0   <- mean(x) / gamma(1 + 1 / k0)
  init_par  <- c(shape = k0, scale = lambda0)
  opt <- optim(
    par     = init_par,
    fn      = nll_weibull,
    data    = x,
    method  = "BFGS",
    hessian = TRUE,
    control = list(reltol = 1e-12, parscale = init_par)
  )
  
  if (opt$convergence != 0) {
    warning(paste("optim() did not converge. Code:", opt$convergence))
  }
  
  k_hat      <- unname(opt$par[1])
  lambda_hat <- unname(opt$par[2])
  params     <- c(shape = k_hat, scale = lambda_hat)
  max_ll     <- ll_func_weibull(params)
  
  # 4. Score function evaluated at the MLE (roots should be close to 0)
  z            <- x / lambda_hat
  score_shape  <- n / k_hat - n * log(lambda_hat) + sum(log(x)) - sum(z^k_hat * log(z))
  score_scale  <- (k_hat / lambda_hat) * (sum(z^k_hat) - n)
  score        <- c(d_shape = score_shape, d_scale = score_scale)
  
  # 5. Observed Fisher Information Matrix and Standard Errors
  fisher_info <- opt$hessian
  rownames(fisher_info) <- colnames(fisher_info) <- c("shape", "scale")
  
  if (abs(det(fisher_info)) < 1e-12) {
    stop("Observed Fisher Information matrix cannot be inverted.")
  }
  var_cov <- solve(fisher_info)
  se      <- sqrt(diag(var_cov))
  names(se) <- c("shape", "scale")
  
  # 6. Symmetric Wald Confidence Intervals
  z_crit  <- qnorm(1 - (1 - conf_level) / 2)
  wald_ci <- cbind(
    lower = params - z_crit * se,
    upper = params + z_crit * se
  )
  rownames(wald_ci) <- c("shape", "scale")
  
  # 7. Profile Likelihood Confidence Intervals using stats4
  nm <- c("shape", "scale")
  if (ci) {
    profile_ci <- profile_ci_matrix(function(u, v) ll_func_weibull(c(u, v)), params, se,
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
    ll_func     = ll_func_weibull
  )
}
