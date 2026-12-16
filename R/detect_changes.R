#' Detect credible parameter changes
#'
#' @param draws Matrix (S x D) or array (S x D x q)
#'   of posterior parameter differences.
#' @param level Credible interval level.
#'
#' @return A list containing posterior summaries
#'   and credible change indicators.

detect_changes <- function(draws, level = 0.95) {
  
  dims <- dim(draws)
  
  stopifnot(
    length(dims) %in% c(2, 3),
    is.numeric(draws),
    all(is.finite(draws)),
    dims[1] >= 2,
    all(dims > 0),
    length(level) == 1,
    is.finite(level),
    level > 0,
    level < 1
  )
  
  # Convert posterior draws to a matrix
  draws_mat <- matrix(
    draws,
    nrow = dims[1]
  )
  
  alpha <- 1 - level
  
  # ============================================================
  # 1. Posterior summaries
  # ============================================================
  
  post_mean <- colMeans(draws_mat)
  post_sd <- apply(draws_mat, 2, sd)
  post_median <- apply(draws_mat, 2, median)
  
  # ============================================================
  # 2. Credible intervals
  # ============================================================
  
  lower <- apply(
    draws_mat, 2, quantile,
    probs = alpha / 2
  )
  
  upper <- apply(
    draws_mat, 2, quantile,
    probs = 1 - alpha / 2
  )
  
  # ============================================================
  # 3. Posterior probabilities
  # ============================================================
  
  p_pos <- colMeans(draws_mat > 0)
  p_neg <- colMeans(draws_mat < 0)
  
  # ============================================================
  # 4. Credible change detection
  # ============================================================
  
  detected <- (lower > 0) | (upper < 0)
  
  direction <- ifelse(
    lower > 0, "Positive",
    ifelse(upper < 0, "Negative", "None")
  )
  
  # ============================================================
  # 5. Output
  # ============================================================
  
  return(list(
    mean = post_mean,
    sd = post_sd,
    median = post_median,
    lower = lower,
    upper = upper,
    p_pos = p_pos,
    p_neg = p_neg,
    detected = detected,
    direction = direction
  ))
}

#' Detect affected variables
#'
#' @param dU_draws Matrix (S x D) of posterior mean differences.
#' @param dW_draws Array (S x D x q) of posterior loading differences.
#' @param factors Indices of retained estimated factors.
#'   If NULL, all factors are considered.
#' @param level Credible interval level.
#'
#' @return A list containing variable-level detection
#'   and detailed parameter-level results.

detect_variables <- function(
    dU_draws,
    dW_draws,
    factors = NULL,
    level = 0.95
) {
  
  stopifnot(
    is.matrix(dU_draws),
    length(dim(dW_draws)) == 3,
    ncol(dU_draws) == dim(dW_draws)[2]
  )
  
  D <- ncol(dU_draws)
  q <- dim(dW_draws)[3]
  
  # Variable names
  var_names <- colnames(dU_draws)
  
  if (is.null(var_names)) {
    var_names <- paste0("Var.", seq_len(D))
  }
  
  # ============================================================
  # 1. Factor selection
  # ============================================================
  
  if (is.null(factors)) {
    factors <- seq_len(q)
  }
  
  stopifnot(
    is.numeric(factors),
    length(factors) > 0,
    all(is.finite(factors)),
    all(factors == as.integer(factors)),
    all(factors %in% seq_len(q)),
    !anyDuplicated(factors)
  )
  
  dW_selected <- dW_draws[
    , , factors, drop = FALSE
  ]
  
  # ============================================================
  # 2. Parameter-level detection
  # ============================================================
  
  results_U <- detect_changes(
    draws = dU_draws,
    level = level
  )
  
  results_W <- detect_changes(
    draws = dW_selected,
    level = level
  )
  
  # ============================================================
  # 3. Variable-level detection
  # ============================================================
  
  detected_U <- results_U$detected
  
  detected_W <- matrix(
    results_W$detected,
    nrow = D,
    ncol = length(factors)
  )
  
  detected_var_W <- apply(
    detected_W, 1, any
  )
  
  detected <- detected_U | detected_var_W
  
  # ============================================================
  # 4. Type of change
  # ============================================================
  
  change_type <- ifelse(
    detected_U & detected_var_W, "Both",
    ifelse(
      detected_U, "Mean",
      ifelse(detected_var_W, "Structure", "None")
    )
  )
  
  variables <- data.frame(
    Variable = var_names,
    DeltaU = detected_U,
    DeltaW = detected_var_W,
    Detected = detected,
    Change_type = change_type
  )
  
  # ============================================================
  # 5. Output
  # ============================================================
  
  return(list(
    variables = variables,
    DeltaU = results_U,
    DeltaW = results_W,
    detected_W = detected_W,
    selected_vars = which(detected),
    factors = factors,
    level = level
  ))
}