#' Fit the Bayesian latent factor model to the control group
#'
#' Estimates the reference mean vector and loading structure
#' using a Bayesian latent factor model with a regularized
#' horseshoe prior.
#'
#' @param Y1 Standardized control data matrix.
#' @param Rot Fixed orthogonal rotation matrix.
#' @param q Maximum number of latent factors.
#' @param a_sigma,b_sigma Residual variance prior parameters.
#' @param a_c,b_c Slab variance prior parameters.
#' @param tau0_global Global shrinkage prior scale.
#' @param tau0_local Factor-specific shrinkage prior scales.
#' @param mu_U0 Prior mean vector for U.
#' @param kappa_U0 Prior precision scaling parameter.
#' @param a_U0,b_U0 Mean variance prior parameters.
#' @param chains Number of MCMC chains.
#' @param parallel_chains Number of parallel chains.
#' @param iter_warmup Number of warmup iterations per chain.
#' @param iter_sampling Number of sampling iterations per chain.
#' @param adapt_delta Target acceptance probability.
#' @param max_treedepth Maximum tree depth.
#' @param seed Random seed.
#' @param output_dir Directory for Stan output files.
#' @param stan_file Path to the control Stan model.
#'
#' @return A CmdStanMCMC object.

fit_control <- function(
    Y1,
    Rot,
    q = 10,
    a_sigma = 0.001,
    b_sigma = 0.001,
    a_c = 2,
    b_c = 2,
    tau0_global = 0.003,
    tau0_local = NULL,
    mu_U0 = NULL,
    kappa_U0 = 1,
    a_U0 = 2,
    b_U0 = 1,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 4000,
    iter_sampling = 3000,
    adapt_delta = 0.999,
    max_treedepth = 18,
    seed = 1573,
    output_dir = NULL,
    stan_file = "stan/control_model.stan") {
  
  # ------------------------------------------------------------
  # 1. Model dimensions
  # ------------------------------------------------------------
  
  N <- nrow(Y1)
  D <- ncol(Y1)
  
  stopifnot(
    is.matrix(Y1),
    is.numeric(Y1),
    all(is.finite(Y1)),
    N >= 2,
    D >= 2,
    length(q) == 1L,
    q >= 2,
    q < D,
    q == as.integer(q),
    is.matrix(Rot),
    all(dim(Rot) == c(D, D)),
    all(is.finite(Rot))
  )
  
  if (!isTRUE(all.equal(
    crossprod(Rot),
    diag(D),
    tolerance = 1e-8
  ))) {
    stop("The rotation matrix must be orthogonal.")
  }
  
  noff <- D * q - q * (q + 1) / 2
  
  # Default factor-specific shrinkage scales
  if (is.null(tau0_local)) {
    tau0_local <- rep(1, q)
  }
  
  if (is.null(mu_U0)) {
    mu_U0 <- colMeans(Y1)
  }
  
  stopifnot(
    length(tau0_local) == q,
    all(tau0_local > 0)
  )
  
  stopifnot(
    is.numeric(mu_U0),
    length(mu_U0) == D,
    all(is.finite(mu_U0))
  )
  
  # ------------------------------------------------------------
  # 2. Stan data
  # ------------------------------------------------------------
  
  stan_data <- list(
    N = N,
    D = D,
    q = q,
    noff = noff,
    X = Y1,
    R = Rot,
    a_sigma = a_sigma,
    b_sigma = b_sigma,
    a_c = a_c,
    b_c = b_c,
    tau0_global = tau0_global,
    tau0_local = tau0_local,
    mu_U0 = mu_U0,
    kappa_U0 = kappa_U0,
    a_U0 = a_U0,
    b_U0 = b_U0
  )
  
  # ------------------------------------------------------------
  # 3. Initialization
  # ------------------------------------------------------------
  
  init_fun <- function() {
    list(
      log_tau_global = log(0.01),
      log_tau_local = log(stan_data$tau0_local),
      c2 = 1,
      lambda = rep(1, noff + q),
      sigma2 = 1,
      s2_U0 = 1,
      U = as.numeric(stan_data$mu_U0),
      diag_raw = rep(0.3, q),
      offdiag_raw = rep(0, noff),
      Z_col = replicate(
        q, rep(0, N), simplify = FALSE
      )
    )
  }
  
  # ------------------------------------------------------------
  # 4. Compile the Stan model
  # ------------------------------------------------------------
  
  model <- cmdstanr::cmdstan_model(stan_file)
  
  # ------------------------------------------------------------
  # 5. Posterior sampling
  # ------------------------------------------------------------
  
  fit <- model$sample(
    data = stan_data,
    chains = chains,
    parallel_chains = parallel_chains,
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth,
    init = init_fun,
    output_dir = output_dir,
    save_warmup = FALSE,
    seed = seed
  )
  
  return(fit)
}