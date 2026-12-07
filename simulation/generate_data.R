#' Generate simulated data for the three simulation scenarios
#'
#' Generates multivariate data for a control group and a treated
#' group using a latent factor model. Treatment-induced changes
#' are introduced in the mean vector, the loading matrix, or both,
#' depending on the selected simulation scenario.
#'
#' @param r Integer. Simulation replicate index.
#' @param scenario Integer. Simulation scenario:
#'   1 = changes in both means and loadings;
#'   2 = changes in loadings only;
#'   3 = changes in means only.
#' @param n1 Integer. Sample size of the control group.
#' @param n2 Integer. Sample size of the treated group.
#' @param base_seed Integer. Base seed for reproducibility.
#' @param sigma_eps Numeric. Residual standard deviation.
#' @param sd_load Numeric. Standard deviation used to generate
#'   the non-zero random loadings.
#'
#' @return A list containing:
#'   - X1, X2: raw data matrices;
#'   - Y1, Y2: standardized data matrices;
#'   - X: combined standardized data matrix;
#'   - group: group membership factor;
#'   - W1, W2: true loading matrices;
#'   - U1, U2: true mean vectors;
#'   - Delta_W, Delta_U: true treatment-induced changes;
#'   - Sigma_control, Sigma_treated: true latent covariance matrices;
#'   - signal_vars_U, signal_vars_W: affected variable indices;
#'   - signal_vars: all affected variable indices;
#'   - center, scale: control-based standardization parameters.
#'
#' @examples
#' sim <- gen_simu(r = 1, scenario = 1)
#' dim(sim$Y1)
#' sim$signal_vars

gen_simu <- function(r,
                     scenario = 1,
                     n1 = 60,
                     n2 = 40,
                     base_seed = 1234,
                     sigma_eps = 0.1,
                     sd_load = 0.5) {
  
  # ------------------------------------------------------------
  # 1. Simulation settings
  # ------------------------------------------------------------
  
  stopifnot(
    length(scenario) == 1L,
    scenario %in% 1:3,
    n1 >= 2,
    n2 >= 2,
    sigma_eps > 0,
    sd_load >= 0
  )
  
  set.seed(base_seed + r)
  
  D <- 20
  q1 <- 4
  q2 <- 4
  
  # ------------------------------------------------------------
  # 2. Control group
  # ------------------------------------------------------------
  
  # Loading matrix
  W1 <- matrix(0, nrow = D, ncol = q1)
  
  W1[1:4, 1]   <- rnorm(4, mean = 2, sd = sd_load)
  W1[5:7, 2]   <- rnorm(3, mean = 2, sd = sd_load)
  W1[8:10, 3]  <- rnorm(3, mean = 2, sd = sd_load)
  W1[11:20, 4] <- rnorm(10, mean = 2, sd = sd_load)
  
  # Cross-loadings
  W1[4, 2]  <- 4
  W1[10, 1] <- -4
  W1[7, 3]  <- -3
  
  # Mean vector
  U1 <- rep(0, D)
  
  # Centered latent scores
  Z1 <- matrix(rnorm(n1 * q1), nrow = n1, ncol = q1)
  Z1 <- sweep(Z1, 2, colMeans(Z1), "-")
  
  # Residual errors
  E1 <- matrix(
    rnorm(n1 * D, sd = sigma_eps),
    nrow = n1,
    ncol = D
  )
  
  # Observed data
  X1 <- sweep(Z1 %*% t(W1) + E1, 2, U1, "+")
  
  # Latent covariance matrix
  Sigma_control <- W1 %*% t(W1)
  
  # ------------------------------------------------------------
  # 3. Treatment-induced changes
  # ------------------------------------------------------------
  
  W2 <- W1
  U2 <- U1
  
  if (scenario == 1) {
    
    # Scenario 1: changes in both means and loadings
    
    W2[5, 4] <- 4
    W2[5, 2] <- 0
    
    U2[c(7, 8, 18, 6)] <- c(10, 15, -15, -9)
    
  } else if (scenario == 2) {
    
    # Scenario 2: changes in loadings only
    
    W2[5, 4]  <- 4
    W2[5, 2]  <- 0
    W2[10, 1] <- -2
    W2[6, 3]  <- 2
    W2[20, 4] <- 4
    
  } else if (scenario == 3) {
    
    # Scenario 3: changes in means only
    
    U2[c(8, 16, 12, 3)] <- c(10, 15, -15, -9)
  }
  
  # True treatment-induced changes
  Delta_U <- U2 - U1
  Delta_W <- W2 - W1
  
  # True affected variables
  signal_vars_U <- which(Delta_U != 0)
  signal_vars_W <- which(rowSums(abs(Delta_W)) > 0)
  
  signal_vars <- sort(union(signal_vars_U, signal_vars_W))
  
  # ------------------------------------------------------------
  # 4. Treated group
  # ------------------------------------------------------------
  
  # Centered latent scores
  Z2 <- matrix(rnorm(n2 * q2), nrow = n2, ncol = q2)
  Z2 <- sweep(Z2, 2, colMeans(Z2), "-")
  
  # Residual errors
  E2 <- matrix(
    rnorm(n2 * D, sd = sigma_eps),
    nrow = n2,
    ncol = D
  )
  
  # Observed data
  X2 <- sweep(Z2 %*% t(W2) + E2, 2, U2, "+")
  
  # Latent covariance matrix
  Sigma_treated <- W2 %*% t(W2)
  
  # ------------------------------------------------------------
  # 5. Control-based standardization
  # ------------------------------------------------------------
  
  Y1 <- scale(X1, center = TRUE, scale = TRUE)
  
  sd_vec_Y1 <- attr(Y1, "scaled:scale")
  mean_vec_Y1 <- attr(Y1, "scaled:center")
  
  Y2 <- scale(
    X2,
    center = mean_vec_Y1,
    scale = sd_vec_Y1
  )
  
  # Combined standardized data
  X <- rbind(Y1, Y2)
  
  # Group membership
  group <- factor(
    c(rep("Control", n1),
      rep("Treated", n2))
  )
  
  # ------------------------------------------------------------
  # 6. Output
  # ------------------------------------------------------------
  
  return(list(
    X1 = X1,
    X2 = X2,
    X = X,
    Y1 = Y1,
    Y2 = Y2,
    group = group,
    W1 = W1,
    W2 = W2,
    U1 = U1,
    U2 = U2,
    Delta_W = Delta_W,
    Delta_U = Delta_U,
    Sigma_control = Sigma_control,
    Sigma_treated = Sigma_treated,
    signal_vars_U = signal_vars_U,
    signal_vars_W = signal_vars_W,
    signal_vars = signal_vars,
    center = mean_vec_Y1,
    scale = sd_vec_Y1
  ))
}
