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
#' @description Identifies and removes columns of a model matrix that are
#' linearly dependent on other columns, as used by \code{dlmtree()} before
#' fitting fixed effects.
#'
#' @details Constant columns are handled first: all-zero columns are removed,
#' and only the first nonzero constant column (typically the intercept) is
#' retained. Remaining non-constant columns are scaled to unit norm, and are
#' centered when an intercept-like constant column is present (centering is
#' then rank-preserving). Rank is determined by a pivoted QR decomposition of
#' this standardized matrix itself, rather than its cross product, so that the
#' check does not depend on covariate units or offsets (e.g. a calendar year
#' covariate is not mistaken for a copy of the intercept). Only the rank
#' check uses the standardized matrix; the returned matrix contains the
#' original, unscaled columns.
#'
#' @param Z a model matrix with column names (e.g. from \code{model.matrix()})
#' @param tol tolerance for detecting linear dependence, passed to
#' \code{qr()}
#'
#' @returns A list with elements:
#' \describe{
#'   \item{Z}{the model matrix with collinear columns removed, columns kept in
#'   their original order}
#'   \item{dropped}{character vector of the names of removed columns}
#' }
#' @keywords internal
#'
#' @examples
#' d <- data.frame(a = rnorm(10), b = rnorm(10))
#' d$c <- d$a + d$b
#' dropCollinear(model.matrix(~ a + b + c, d))$dropped  # "c"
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
#' @description Replaces factor, character, or logical variables that take
#' fewer than two distinct values with a constant numeric column, so that
#' \code{model.matrix()} can be called on the model frame.
#'
#' @details Subsetting data can leave a categorical covariate with a single
#' observed level, which causes \code{model.matrix()} to fail with "contrasts
#' can be applied only to factors with 2 or more levels". Such a variable is
#' constant and carries no information beyond the intercept. Replacing it
#' with a column of ones allows the model matrix to be built; the resulting
#' column (and any interactions that become duplicates of other columns) is
#' then removed by \code{dropCollinear()} and reported as a dropped
#' collinear covariate. In a model without an intercept the constant column
#' is retained and acts as the intercept. The response variable is never
#' modified.
#'
#' @param mf a model frame (e.g. from \code{model.frame()})
#' @param tf the terms object used to create \code{mf}, used to identify the
#' response column
#'
#' @returns The model frame \code{mf} with single-level categorical variables
#' replaced by constant numeric columns.
#' @keywords internal
#'
#' @examples
#' d <- data.frame(y = rnorm(5), x = rnorm(5), f = factor(rep("a", 5)))
#' tf <- terms(y ~ x + f)
#' mf <- fixSingleLevel(model.frame(tf, d), tf)
#' model.matrix(tf, mf)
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
#' @description Matches the columns of a model matrix built from new data to
#' the fixed effect coefficients of a fitted model, as used by
#' \code{predict.hdlm()} and \code{predict.hdlmm()}.
#'
#' @details Columns of \code{z} that were removed from the fitted model by
#' \code{dropCollinear()} are removed with a warning, since they have no
#' corresponding coefficient. The remaining columns are reordered to match
#' \code{colnames(gamma)}. An error is raised if any fitted coefficient has no
#' matching column in \code{z} (for example, when \code{new.data} is missing a
#' factor level present in the original data).
#'
#' @param z model matrix built from \code{new.data}
#' @param gamma matrix of fixed effect posterior draws, with one named column
#' per covariate (the \code{gamma} element of a fitted model)
#' @param dropped character vector of covariates dropped when fitting the
#' model (the \code{droppedCovar} element of a fitted model)
#'
#' @returns A model matrix with columns matching \code{colnames(gamma)}.
#' @keywords internal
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
