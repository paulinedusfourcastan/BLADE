# =============================================================================
# Initialization for the control group model
# =============================================================================

init_control <- function(
    Y1,
    Rot,
    q,
    jitter = 0.05,
    eps = 1e-8) {
  
  N <- nrow(Y1)
  D <- ncol(Y1)
  noff <- D * q - q * (q + 1) / 2
  
  stopifnot(
    q < min(N, D),
    jitter >= 0,
    eps > 0
  )
  
  # ------------------------------------------------------------
  # Center the control data
  # ------------------------------------------------------------
  
  U_init <- colMeans(Y1)
  
  Y_centered <- sweep(
    Y1, 2, U_init, "-"
  )
  
  # ------------------------------------------------------------
  # ------------------------------------------------------------
  
  eig <- eigen(
    crossprod(Y_centered) / N,
    symmetric = TRUE
  )
  
  eig_values <- pmax(eig$values, 0)
  
  sigma2_init <- max(
    mean(eig_values[(q + 1):D]),
    eps
  )
  
  W_init <- sweep(
    eig$vectors[, seq_len(q), drop = FALSE],
    2,
    sqrt(pmax(
      eig_values[seq_len(q)] - sigma2_init,
      eps
    )),
    "*"
  )
  
  M <- crossprod(W_init) +
    sigma2_init * diag(q)
  
  Z_init <- Y_centered %*% W_init %*%
    solve(M)
  
  # ------------------------------------------------------------
  # ------------------------------------------------------------
  
  L_init <- crossprod(Rot, W_init)
  
  qr_L <- qr(
    t(L_init[seq_len(q), , drop = FALSE])
  )
  
  Q <- qr.Q(qr_L)
  
  L_init <- L_init %*% Q
  
  # Enforce a positive diagonal
  signs <- sign(diag(L_init))
  signs[signs == 0] <- 1
  
  Q <- sweep(Q, 2, signs, "*")
  
  L_init <- crossprod(Rot, W_init) %*% Q
  Z_init <- Z_init %*% Q
  
  # Remove numerical errors above the diagonal
  L_init[upper.tri(L_init)] <- 0
  
  # ------------------------------------------------------------
  # ------------------------------------------------------------
  
  L_init <- L_init * matrix(
    exp(rnorm(D * q, 0, jitter)),
    nrow = D,
    ncol = q
  )
  
  diag(L_init) <- pmax(
    diag(L_init), eps
  )
  
  Z_init <- Z_init + matrix(
    rnorm(N * q, 0, jitter),
    nrow = N,
    ncol = q
  )
  
  # Enforce the sum-to-zero constraint
  Z_init <- sweep(
    Z_init, 2, colMeans(Z_init), "-"
  )
  
  # ------------------------------------------------------------
  # ------------------------------------------------------------
  
  tau_global_init <- 0.1
  
  factor_norms <- sqrt(
    colSums(L_init^2)
  )
  
  tau_local_init <- pmax(
    factor_norms / sqrt(D),
    0.01
  )
  
  tau_init <- tau_global_init *
    tau_local_init
  
  c2_init <- max(
    1,
    max(abs(L_init))^2
  )
  
  # Extract free loading parameters
  L_diag <- diag(L_init)
  L_offdiag <- L_init[lower.tri(L_init)]
  
  # Factor index for each free parameter
  factor_index <- c(
    seq_len(q),
    rep(seq_len(q), times = D - seq_len(q))
  )
  
  L_free <- c(L_diag, L_offdiag)
  
  tau_free <- tau_init[factor_index]
  
  # Loading-specific shrinkage initialization
  lambda_init <- pmax(
    1,
    abs(L_free) / tau_free
  )
  
  lambda_tilde_init <- sqrt(
    c2_init * lambda_init^2 /
      (c2_init + tau_free^2 * lambda_init^2)
  )
  
  # Invert the regularized horseshoe transformation
  raw_init <- L_free /
    (tau_free * lambda_tilde_init)
  
  # ------------------------------------------------------------
  # Return Stan initialization
  # ------------------------------------------------------------
  
  list(
    log_tau_global = log(tau_global_init),
    log_tau_local = log(tau_local_init),
    c2 = c2_init,
    lambda = lambda_init,
    sigma2 = sigma2_init,
    s2_U0 = 1,
    U = as.numeric(U_init),
    diag_raw = raw_init[seq_len(q)],
    offdiag_raw = raw_init[q + seq_len(noff)],
    Z_col = lapply(
      seq_len(q),
      function(j) as.numeric(Z_init[, j])
    )
  )
}
