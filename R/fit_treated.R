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
#' @param tau_global_init Initial global shrinkage parameter.
#' @param tau_local_init Initial factor-specific shrinkage parameters.
#' @param c2_init Initial slab variance.
#' @param lambda_init Initial local shrinkage parameters.
#' @param sigma2_init Initial residual variance.
#' @param DeltaU_init Initial mean difference vector.
#' @param delta_diag_raw_init Initial raw diagonal loading differences.
#' @param delta_offdiag_raw_init Initial raw off-diagonal loading differences.
#' @param Z_init Initial latent score matrix.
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
    # Initial values 
    tau_global_init = NULL,
    tau_local_init = NULL,
    c2_init = NULL,
    lambda_init = NULL,
    sigma2_init = NULL,
    DeltaU_init = NULL,
    delta_diag_raw_init = NULL,
    delta_offdiag_raw_init = NULL,
    Z_init = NULL,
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
  
  # Default initial values
  if (is.null(tau_global_init)) {tau_global_init <- tau0_global}
    
  if (is.null(tau_local_init)) {tau_local_init <- tau0_local}
  
  if (is.null(lambda_init)) {lambda_init <- rep(1, noff + q)}
  
  if (is.null(DeltaU_init)) {DeltaU_init <- rep(0, D)}
  
  if (is.null(delta_diag_raw_init)) {delta_diag_raw_init <- rep(0, q)}
  
  if (is.null(delta_offdiag_raw_init)) {delta_offdiag_raw_init <- rep(0, noff)}
  
  if (is.null(Z_init)) {Z_init <- matrix(0, nrow = N, ncol = q)}
  
  # Check initial values
  stopifnot(
    length(tau_global_init) == 1L,
    is.finite(tau_global_init),
    tau_global_init > 0,
    length(tau_local_init) == q,
    all(is.finite(tau_local_init)),
    all(tau_local_init > 0),
    length(c2_init) == 1L,
    is.finite(c2_init),
    c2_init > 0,
    length(lambda_init) == noff + q,
    all(is.finite(lambda_init)),
    all(lambda_init > 0),
    length(sigma2_init) == 1L,
    is.finite(sigma2_init),
    sigma2_init > 0,
    length(DeltaU_init) == D,
    all(is.finite(DeltaU_init)),
    length(delta_diag_raw_init) == q,
    all(is.finite(delta_diag_raw_init)),
    length(delta_offdiag_raw_init) == noff,
    all(is.finite(delta_offdiag_raw_init)),
    is.matrix(Z_init),
    all(dim(Z_init) == c(N, q)),
    all(is.finite(Z_init))
  )
  
  # Enforce the sum-to-zero constraint
  Z_init <- sweep(Z_init, 2, colMeans(Z_init), "-")
  
  # Initial values passed to Stan
  init_fun <- function() {
    list(
      log_tau_global = log(tau_global_init),
      log_tau_local = log(tau_local_init),
      c2 = c2_init,
      lambda = as.numeric(lambda_init),
      sigma2 = sigma2_init,
      DeltaU = as.numeric(DeltaU_init),
      delta_diag_raw = as.numeric(delta_diag_raw_init),
      delta_offdiag_raw = as.numeric(delta_offdiag_raw_init),
      Z_col = lapply(
        seq_len(q),
        function(j) as.numeric(Z_init[, j])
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
