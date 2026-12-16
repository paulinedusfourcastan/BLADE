#' Preprocess control and treated data
#'
#' Standardizes both groups using the empirical means and
#' standard deviations of the control group.
#' Computes a common orthogonal rotation matrix using the
#' QR decomposition of the standardized control cross-product
#' matrix.
#'
#' @param X1 Numeric matrix of control observations (n1 x D).
#' @param X2 Numeric matrix of treated observations (n2 x D).
#'
#' @return A list containing:
#'   - Y1, Y2: standardized data matrices;
#'   - center: control means;
#'   - scale: control standard deviations;
#'   - mean_Y1: standardized control means;
#'   - Rot: common orthogonal rotation matrix;
#'   - n1, n2: group sample sizes;
#'   - D: number of observed variables.

preprocessing <- function(X1, X2) {
  
  X1 <- as.matrix(X1)
  X2 <- as.matrix(X2)
  
  # Check input data
  stopifnot(
    is.numeric(X1),
    is.numeric(X2),
    ncol(X1) == ncol(X2),
    ncol(X1) >= 1,
    nrow(X1) >= 2,
    nrow(X2) >= 1,
    all(is.finite(X1)),
    all(is.finite(X2))
  )
  
  # Check variable names and ordering
  if (!identical(colnames(X1), colnames(X2))) {
    stop("Both groups must have the same variable names and order.")
  }
  
  # Check for constant variables in the control group
  if (any(apply(X1, 2, sd) == 0)) {
    stop("The control group contains constant variables.")
  }
  
  # Standardize the control group
  Y1 <- scale(X1, center = TRUE, scale = TRUE)
  
  center <- attr(Y1, "scaled:center")
  scale_vec <- attr(Y1, "scaled:scale")
  
  # Standardize the treated group using control parameters
  Y2 <- scale(X2, center = center, scale = scale_vec)
  
  # Common orthogonal rotation matrix
  Rot <- qr.Q(qr(t(Y1) %*% Y1))
  
  return(list(
    Y1 = Y1,
    Y2 = Y2,
    center = center,
    scale = scale_vec,
    mean_Y1 = colMeans(Y1),
    Rot = Rot,
    n1 = nrow(Y1),
    n2 = nrow(Y2),
    D = ncol(Y1)
  ))
}
