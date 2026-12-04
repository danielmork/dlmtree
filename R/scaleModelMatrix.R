#' scaleModelMatrix
#'
#' @title Centers and scales a matrix
#' @description Method for centering and scaling a matrix
#'
#' @param M a matrix to center and scale
#'
#' @returns a scaled matrix
#' @export
#'
scaleModelMatrix <- function(M)
{
  if (is.vector(M)) {
    vec <- TRUE
    M   <- as.matrix(M)
  } else {
    vec <- FALSE
  }

  M.center  <- sapply(1:ncol(M), function(j) ifelse(diff(range(M[,j])) > 0 & length(unique(M[,j])) > 2, mean(M[,j]), 0))
  M.scale   <- sapply(1:ncol(M), function(j) sqrt(sum((M[,j] - M.center[j])^2)))
  M         <- scale(M, center = M.center, scale = M.scale)

  if (vec) {
    M <- as.vector(M)
  }

  return(M)
}


#' dropCollinear
#'
#' @title Removes exactly collinear columns from a model matrix
#' @description Identifies columns of a model matrix that are linearly
#' dependent on other columns. Non-constant columns are scaled (and centered
#' when an intercept is present) before a pivoted QR decomposition of the
#' matrix itself (not its cross product), so the check does not depend on
#' covariate units or offsets.
#'
#' @param Z a model matrix with column names
#' @param tol tolerance passed to `qr()`
#'
#' @returns a list with the reduced matrix `Z` and the names of `dropped` columns
#' @keywords internal
#' @noRd
#'
dropCollinear <- function(Z, tol = 1e-7)
{
  if (ncol(Z) == 0)
    return(list(Z = Z, dropped = character(0)))

  # Constant columns: keep only the first nonzero one (the intercept)
  const   <- apply(Z, 2, function(z) all(z == z[1]))
  zero    <- const & apply(Z, 2, function(z) all(z == 0))
  extra   <- const & !zero & (cumsum(const & !zero) > 1)
  cand    <- which(!zero & !extra)

  # Center non-constant columns only when an intercept is present (centering
  # is then rank-preserving); always scale to unit norm
  Zs  <- Z[, cand, drop = FALSE]
  nc  <- !const[cand]
  ctr <- any(const[cand])
  if (any(nc))
    Zs[, nc] <- apply(Zs[, nc, drop = FALSE], 2, function(z) {
      if (ctr) z <- z - mean(z)
      z / sqrt(sum(z^2))
    })

  QR   <- qr(Zs, tol = tol)
  keep <- sort(cand[QR$pivot[seq_len(QR$rank)]])

  list(Z = Z[, keep, drop = FALSE],
       dropped = colnames(Z)[-keep])
}


#' fixSingleLevel
#'
#' @title Replaces single-level categorical variables in a model frame
#' @description Factor, character, or logical variables with fewer than two
#' distinct values (e.g. after subsetting) cause `model.matrix()` to fail when
#' building contrasts. Such variables are replaced by a constant numeric
#' column, which `dropCollinear()` subsequently removes as collinear with the
#' intercept (along with any interactions that become duplicates).
#'
#' @param mf a model frame
#' @param tf the terms object used to create `mf`
#'
#' @returns the model frame with single-level categorical variables replaced
#' @keywords internal
#' @noRd
#'
fixSingleLevel <- function(mf, tf)
{
  resp <- attr(tf, "response")
  one  <- vapply(seq_along(mf), function(j) {
    j != resp &&
      (is.factor(mf[[j]]) || is.character(mf[[j]]) || is.logical(mf[[j]])) &&
      length(unique(mf[[j]])) < 2
  }, logical(1))

  for (j in which(one))
    mf[[j]] <- rep(1, nrow(mf))

  mf
}


#' alignPredictZ
#'
#' @title Aligns a prediction model matrix with fitted coefficients
#' @description Removes columns of `z` that were dropped from the fitted model
#' due to collinearity (with a warning) and orders the remaining columns to
#' match the fitted coefficients `gamma`.
#'
#' @param z model matrix built from `new.data`
#' @param gamma matrix of fixed effect draws with named columns
#' @param dropped names of covariates dropped when fitting the model
#'
#' @returns a model matrix whose columns match `colnames(gamma)`
#' @keywords internal
#' @noRd
#'
alignPredictZ <- function(z, gamma, dropped)
{
  dropNew <- intersect(colnames(z), dropped)
  if (length(dropNew) > 0) {
    warning("variables {", paste0(dropNew, collapse = ", "),
            "} in `new.data` were dropped from the fitted model due to ",
            "perfect collinearity and are ignored in prediction")
    z <- z[, setdiff(colnames(z), dropNew), drop = FALSE]
  }

  miss <- setdiff(colnames(gamma), colnames(z))
  if (length(miss) > 0)
    stop("covariate columns {", paste0(miss, collapse = ", "),
         "} of the fitted model could not be constructed from `new.data`")

  z[, colnames(gamma), drop = FALSE]
}
