#' Extract posterior draws of a matrix-valued parameter
#'
#' Converts posterior draws of a Stan matrix parameter into
#' a three-dimensional array.
#'
#' @param draws Posterior draws from a CmdStanR model.
#' @param name Character. Stan parameter name.
#' @param nrow_mat Integer. Number of matrix rows.
#' @param ncol_mat Integer. Number of matrix columns.
#'
#' @return An array of dimensions S x nrow_mat x ncol_mat,
#'   where S is the number of posterior draws.

extract_matrix_draws <- function(draws,
                                 name,
                                 nrow_mat,
                                 ncol_mat) {
  
  mat <- posterior::as_draws_matrix(draws)
  
  # Expected parameter names in column-major order
  expected_names <- as.vector(
    outer(
      seq_len(nrow_mat),
      seq_len(ncol_mat),
      function(i, j) {
        paste0(name, "[", i, ",", j, "]")
      }
    )
  )
  
  # Check that all matrix elements are available
  if (!all(expected_names %in% colnames(mat))) {
    stop("Some matrix elements are missing from posterior draws.")
  }
  
  mat <- mat[, expected_names, drop = FALSE]
  
  S <- nrow(mat)
  
  arr <- array(
    NA_real_,
    dim = c(S, nrow_mat, ncol_mat)
  )
  
  for (s in seq_len(S)) {
    arr[s, , ] <- matrix(
      mat[s, ],
      nrow = nrow_mat,
      ncol = ncol_mat
    )
  }
  
  arr
}


#' Orthogonal Procrustes alignment
#'
#' Aligns a loading matrix to a reference loading matrix
#' using an orthogonal transformation.
#'
#' @param W Loading matrix to align (D x q).
#' @param Ref Reference loading matrix (D x q).
#' @return Aligned loading matrix.

align_one <- function(W, Ref) {
  
  stopifnot(identical(dim(W), dim(Ref)))
  
  sv <- svd(t(W) %*% Ref)
  R <- sv$u %*% t(sv$v)
  
  W %*% R
}


#' Varimax rotation of the reference loading matrix
#'
#' @param W_ref Reference loading matrix (D x q).
#' @return Rotated loading matrix and rotation matrix.

rotate_varimax_ref <- function(W_ref) {
  
  vr <- stats::varimax(W_ref)
  
  list(
    W_rot = unclass(vr$loadings),
    R = vr$rotmat
  )
}


#' Apply a common rotation to posterior matrix draws
#'
#' @param M_arr Posterior draws array (S x p x q) where p is the number of
#'  variables or observations.
#' @param R Orthogonal rotation matrix (q x q).
#' @return Rotated posterior draws array (S x D x q).

rotate_array <- function(M_arr, R) {
  
  stopifnot(length(dim(M_arr)) == 3L)
  
  S <- dim(M_arr)[1]
  p <- dim(M_arr)[2]
  q <- dim(M_arr)[3]
  
  stopifnot(
    is.matrix(R),
    all(dim(R) == c(q, q))
  )
  
  out <- array(NA_real_, dim = c(S, p, q))
  
  for (s in seq_len(S)) {
    M_s <- matrix(M_arr[s, , ], nrow = p, ncol = q)
    out[s, , ] <- M_s %*% R
  }
  
  out
}

#' Reorder estimated factors according to a reference matrix
#'
#' @param W Estimated loading matrix (D x q).
#' @param Ref Reference loading matrix (D x q_ref).
#'
#' @return A list containing the reordered loading matrix,
#'   factor permutation, sign corrections, and similarity matrix.

reorder_factors <- function(W, Ref) {
  
  stopifnot(
    is.matrix(W),
    is.matrix(Ref),
    is.numeric(W),
    is.numeric(Ref),
    all(is.finite(W)),
    all(is.finite(Ref)),
    nrow(W) == nrow(Ref),
    ncol(W) >= ncol(Ref)
  )
  
  q <- ncol(W)
  q_ref <- ncol(Ref)
  
  # Compute column norms
  
  norm_W <- sqrt(colSums(W^2))
  norm_Ref <- sqrt(colSums(Ref^2))
  
  stopifnot(all(norm_Ref > 0))
  
  # Normalize loading columns
  
  W_norm <- sweep(
    W, 2, ifelse(norm_W == 0, 1, norm_W), "/"
  )
  
  Ref_norm <- sweep(Ref, 2, norm_Ref, "/")
  
  # Cosine similarity between reference and estimated factors
  
  similarity <- crossprod(Ref_norm, W_norm)
  
  # Find the optimal factor assignment
  
  matched <- as.integer(
    clue::solve_LSAP(
      abs(similarity),
      maximum = TRUE
    )
  )
  
  # Place unmatched factors at the end
  
  unmatched <- setdiff(seq_len(q), matched)
  
  permutation <- c(matched, unmatched)
  
  # Determine sign corrections
  
  signs <- sign(
    similarity[cbind(seq_len(q_ref), matched)]
  )
  
  signs[signs == 0] <- 1
  
  signs <- c(signs, rep(1, length(unmatched)))
  
  # Reorder and sign-correct loading columns
  
  W_reordered <- sweep(
    W[, permutation, drop = FALSE],
    2,
    signs,
    "*"
  )
  
  colnames(W_reordered) <- paste0(
    "Fact.", seq_len(q)
  )
  
  return(list(
    W = W_reordered,
    permutation = permutation,
    signs = signs,
    similarity = similarity,
    matched_similarity = abs(
      similarity[cbind(seq_len(q_ref), matched)]
    )
  ))
}
