#' Compute detection performance metrics
#'
#' @param detected Logical vector indicating detected changes.
#' @param truth Logical vector indicating true changes.
#'
#' @return A named vector of detection performance metrics.

compute_detection_metrics <- function(detected, truth) {
  
  stopifnot(
    is.logical(detected),
    is.logical(truth),
    length(detected) == length(truth),
    length(truth) > 0,
    !anyNA(detected),
    !anyNA(truth)
  )
  
  TP <- sum(detected & truth)
  FP <- sum(detected & !truth)
  FN <- sum(!detected & truth)
  TN <- sum(!detected & !truth)
  
  TPR <- if ((TP + FN) > 0) {
    TP / (TP + FN)
  } else {
    NA_real_
  }
  
  FPR <- if ((FP + TN) > 0) {
    FP / (FP + TN)
  } else {
    NA_real_
  }
  
  FDR <- if ((TP + FP) > 0) {
    FP / (TP + FP)
  } else {
    NA_real_
  }
  
  return(c(
    TPR = TPR,
    FPR = FPR,
    FDR = FDR,
    TP = TP,
    FP = FP,
    FN = FN,
    TN = TN
  ))
}

# ==============================================================================
# ==============================================================================

#' Evaluate parameter-level change detection
#'
#' @param draws Matrix or three-dimensional array of
#'   posterior parameter differences.
#' @param truth Vector or matrix of true parameter differences.
#' @param level Credible interval level.
#' @param tol Numerical tolerance for defining true changes.
#'
#' @return A named vector containing MSE, detection metrics
#'   and credible interval coverage.

eval_change_detection <- function(draws,
                                  truth,
                                  level = 0.95,
                                  tol = 1e-10) {
  
  dims <- dim(draws)
  
  stopifnot(
    length(dims) %in% c(2, 3),
    is.numeric(truth),
    all(is.finite(truth)),
    length(tol) == 1,
    is.finite(tol),
    tol >= 0
  )
  
  # Check dimensions
  if (length(dims) == 2) {
    
    stopifnot(
      is.null(dim(truth)),
      length(truth) == dims[2]
    )
    
  } else {
    
    stopifnot(
      identical(dim(truth), dims[-1])
    )
  }
  
  # ============================================================
  # 1. Posterior summaries and change detection
  # ============================================================
  
  results <- detect_changes(
    draws = draws,
    level = level
  )
  
  truth_vec <- as.vector(truth)
  
  detected <- results$detected
  changed <- abs(truth_vec) > tol
  
  # ============================================================
  # 2. Detection metrics
  # ============================================================
  
  metrics <- compute_detection_metrics(
    detected = detected,
    truth = changed
  )
  
  # ============================================================
  # 3. Credible interval coverage
  # ============================================================
  
  coverage <- mean(
    results$lower <= truth_vec &
      results$upper >= truth_vec
  )
  
  # ============================================================
  # 4. Mean squared error
  # ============================================================
  
  mse <- mean(
    (results$mean - truth_vec)^2
  )
  
  # ============================================================
  # 5. Output
  # ============================================================
  
  return(c(
    mse = mse,
    metrics[c("TPR", "FPR", "FDR")],
    coverage = coverage,
    metrics[c("TP", "FP", "FN", "TN")]
  ))
}

# ==============================================================================
# ==============================================================================

#' Evaluate variable-level change detection
#'
#' @param dU_draws Matrix of posterior mean differences.
#' @param dW_draws Array of posterior loading differences.
#' @param dU_true Vector of true mean differences.
#' @param dW_true Matrix of true loading differences.
#' @param level Credible interval level.
#' @param tol Numerical tolerance for defining true changes.
#' @param factors Indices of retained estimated factors.
#'   If NULL, all factors are considered.
#'
#' @return A list containing detection metrics and indices
#'   of detected and truly affected variables.

eval_variable_detection <- function(
    dU_draws,
    dW_draws,
    dU_true,
    dW_true,
    level = 0.95,
    tol = 1e-10,
    factors = NULL
) {
  
  D <- ncol(dU_draws)
  
  stopifnot(
    is.numeric(dU_true),
    is.null(dim(dU_true)),
    length(dU_true) == D,
    is.matrix(dW_true),
    nrow(dW_true) == D,
    ncol(dW_true) > 0,
    all(is.finite(dU_true)),
    all(is.finite(dW_true)),
    length(tol) == 1,
    is.finite(tol),
    tol >= 0
  )
  
  # ============================================================
  # 1. Variable-level change detection
  # ============================================================
  
  detection <- detect_variables(
    dU_draws = dU_draws,
    dW_draws = dW_draws,
    factors = factors,
    level = level
  )
  
  detected_U <- detection$variables$DeltaU
  
  detected_var_W <- detection$variables$DeltaW
  
  detected <- detection$variables$Detected
  
  # ============================================================
  # 2. True variable-level changes
  # ============================================================
  
  # True mean changes
  true_U <- abs(dU_true) > tol
  
  # True loading changes
  true_W <- apply(
    abs(dW_true) > tol,
    1,
    any
  )
  
  # True changes in either means or loadings
  truth <- true_U | true_W
  
  # ============================================================
  # 3. Detection metrics
  # ============================================================
  
  metrics <- compute_detection_metrics(
    detected = detected,
    truth = truth
  )
  
  # ============================================================
  # 4. Output
  # ============================================================
  
  return(list(
    
    metrics = metrics,
    
    detected_vars = which(detected),
    true_vars = which(truth),
    
    true_positive = which(detected & truth),
    false_positive = which(detected & !truth),
    false_negative = which(!detected & truth),
    
    detected_U = which(detected_U),
    detected_W = which(detected_var_W)
  ))
}

# ==============================================================================
# ==============================================================================

#' Compute mean squared error
#'
#' @param estimate Estimated parameters.
#' @param truth True parameter values.
#'
#' @return Mean squared error.

compute_mse <- function(estimate, truth) {
  
  stopifnot(
    length(estimate) == length(truth),
    identical(dim(estimate), dim(truth)),
    all(is.finite(estimate)),
    all(is.finite(truth))
  )
  
  mean((estimate - truth)^2)
}

# ==============================================================================
# ==============================================================================

#' Pad a loading matrix with zero columns
#'
#' @param W Loading matrix.
#' @param q Target number of factors.
#'
#' @return Loading matrix with q columns.

pad_W <- function(W, q) {
  
  stopifnot(
    is.matrix(W),
    q >= ncol(W),
    q == as.integer(q)
  )
  
  cbind(
    W,
    matrix(
      0,
      nrow = nrow(W),
      ncol = q - ncol(W)
    )
  )
}

# ==============================================================================
# ==============================================================================

#' Compute loading matrix MSE after Procrustes alignment
#'
#' @param truth True loading matrix.
#' @param estimate Estimated loading matrix.
#'
#' @return A list containing the MSE and aligned estimate.

mse_procrustes <- function(truth, estimate) {
  
  stopifnot(
    is.matrix(truth),
    is.matrix(estimate),
    nrow(truth) == nrow(estimate)
  )
  
  # Pad the true matrix if necessary
  truth <- pad_W(truth, ncol(estimate))
  
  # Align the estimated matrix with the true matrix
  W_aligned <- align_one(estimate, truth)
  
  # Compute the MSE
  mse <- compute_mse(W_aligned, truth)
  
  return(list(
    mse = mse,
    W_aligned = W_aligned
  ))
}

