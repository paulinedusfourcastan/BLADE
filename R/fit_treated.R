#' Fit the Bayesian latent factor model to the treated group
#'
#' Estimates mean and structural differences relative to
#' the control group using a spike-and-slab prior on mean
#' differences and a regularized horseshoe prior on
#' loading differences.
#'
#' @param Y2 Standardized treated data matrix.
#' @param Rot Fixed orthogonal rotation matrix.
#' @param U0 Reference mean vector.
#' @param L0_diag Diagonal elements of the reference loading matrix.
#' @param L0_offdiag Off-diagonal elements of the reference loading matrix.
#' @param q Maximum number of latent factors.
#' @param a_sigma,b_sigma Residual variance prior parameters.
#' @param a_c,b_c Slab variance prior parameters.
#' @param tau0_global Global shrinkage prior scale.
#' @param tau0_local Factor-specific shrinkage prior scales.
#' @param pi_dU Prior probability of the slab component.
#' @param sigma_spike Standard deviation of the spike component.
#' @param sigma_slab Standard deviation of the slab component.
#' @param chains Number of MCMC chains.
#' @param parallel_chains Number of parallel chains.
#' @param iter_warmup Number of warmup iterations per chain.
#' @param iter_sampling Number of sampling iterations per chain.
#' @param adapt_delta Target acceptance probability.
#' @param max_treedepth Maximum tree depth.
#' @param seed Random seed.
#' @param output_dir Directory for Stan output files.
#' @param stan_file Path to the treated Stan model.
#'
#' @return A CmdStanMCMC object.

fit_treated <- function(
    Y2,
    Rot,
    U0,
    L0_diag,
    L0_offdiag,
    q = 10,
    a_sigma = 0.001,
    b_sigma = 0.001,
    a_c = 2,
    b_c = 4,
    tau0_global = 0.0015,
    tau0_local = NULL,
    pi_dU = 0.4,
    sigma_spike = 0.005,
    sigma_slab = 5,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 4000,
    iter_sampling = 3000,
    adapt_delta = 0.999,
    max_treedepth = 18,
    seed = 122233,
    output_dir = NULL,
    stan_file = "stan/treated_model.stan") {
  
  # ------------------------------------------------------------
  # 1. Model dimensions
  # ------------------------------------------------------------
  
  N <- nrow(Y2)
  D <- ncol(Y2)
  
  stopifnot(
    is.matrix(Y2),
    is.numeric(Y2),
    all(is.finite(Y2)),
    N >= 2,
    D >= 3,
    length(q) == 1L,
    q >= 2,
    q < D,
    q == as.integer(q),
    is.matrix(Rot),
    all(dim(Rot) == c(D, D)),
    all(is.finite(Rot))
  )
  
  stopifnot(
    a_sigma > 0,
    b_sigma > 0,
    a_c > 0,
    b_c > 0,
    tau0_global > 0
  )
  
  noff <- D * q - q * (q + 1) / 2 
  
  # Check reference parameters
  stopifnot(
    length(U0) == D,
    length(L0_diag) == q,
    length(L0_offdiag) == noff,
    all(is.finite(U0)),
    all(is.finite(L0_diag)),
    all(is.finite(L0_offdiag)),
    all(L0_diag >= 0)
  )
  
  if (!isTRUE(all.equal(
    crossprod(Rot),
    diag(D),
    tolerance = 1e-8
  ))) {
    stop("The rotation matrix must be orthogonal.")
  }
  
  # Default factor-specific shrinkage scales
  if (is.null(tau0_local)) {
    tau0_local <- rep(1, q)
  }
  
  stopifnot(
    length(tau0_local) == q,
    all(tau0_local > 0)
  )
  
  # Check spike-and-slab hyperparameters
  stopifnot(
    pi_dU >= 0,
    pi_dU <= 1,
    sigma_spike > 0,
    sigma_slab > sigma_spike
  )
  
  # ------------------------------------------------------------
  # 2. Stan data
  # ------------------------------------------------------------
  
  stan_data <- list(
    N = N,
    D = D,
    q = q,
    noff = noff,
    X = Y2,
    R = Rot,
    a_sigma = a_sigma,
    b_sigma = b_sigma,
    a_c = a_c,
    b_c = b_c,
    tau0_global = tau0_global,
    tau0_local = tau0_local,
    U0 = as.numeric(U0),
    L0_diag = as.numeric(L0_diag),
    L0_offdiag = as.numeric(L0_offdiag),
    pi_dU = pi_dU,
    sigma_spike = sigma_spike,
    sigma_slab = sigma_slab
  )
  
  # ------------------------------------------------------------
  # 3. Initialization
  # ------------------------------------------------------------
  
  init_fun <- function() {
    list(
      log_tau_global = log(0.01),
      log_tau_local = log(stan_data$tau0_local),
      c2 = 1,
      lambda = rep(0.5, noff + q),
      sigma2 = 1,
      DeltaU = rep(0, D),
      delta_diag_raw = rep(0, q),
      delta_offdiag_raw = rep(0, noff),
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
