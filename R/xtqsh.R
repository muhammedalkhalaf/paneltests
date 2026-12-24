#' Quantile Regression Slope Homogeneity Test for Panel Data
#'
#' Tests the null hypothesis of slope homogeneity in panel quantile regressions.
#' Implements the S-hat (chi-squared) and D-hat (standard normal) statistics of
#' Galvao, Juhl, Montes-Rojas and Olmo (2017).
#'
#' @param formula A formula of the form \code{y ~ x1 + x2 + ...} specifying the
#'   dependent variable and covariates.
#' @param data A data frame containing the panel data in long format. Rows
#'   with missing values are not used. Panels left with fewer than \eqn{k + 2}
#'   rows, or whose covariance matrix cannot be computed at one of the
#'   quantiles, are not used at any quantile. A warning reports both.
#' @param index A character vector of length 2 giving the names of the panel
#'   individual and time variables, e.g. \code{c("id", "time")}.
#' @param tau A numeric vector of quantile levels, each strictly between 0 and 1.
#' @param bw Bandwidth rule for the kernel estimate of the density. Either
#'   \code{"hallsheather"} (default) or \code{"bofinger"}.
#' @param marginal Logical. If \code{TRUE}, per-variable marginal slope
#'   homogeneity tests are also computed. Default is \code{FALSE}.
#'
#' @return An object of class \code{"xtqsh"} with the following components:
#'   \describe{
#'     \item{S}{Numeric vector of S-hat statistics (one per quantile).}
#'     \item{D}{Numeric vector of D-hat statistics (one per quantile).}
#'     \item{pval_S}{p-values for S-hat (chi-squared distribution).}
#'     \item{pval_D}{p-values for D-hat (standard normal).}
#'     \item{S_ols}{S-hat statistic for the mean (OLS) regression.}
#'     \item{D_ols}{D-hat statistic for the mean (OLS) regression.}
#'     \item{pval_S_ols}{p-value for S_ols.}
#'     \item{pval_D_ols}{p-value for D_ols.}
#'     \item{beta_md}{Matrix of minimum-distance QR estimates (quantiles x regressors).}
#'     \item{beta_md_se}{Matrix of MD-QR standard errors.}
#'     \item{beta_all}{Array of per-panel QR coefficients (panels x regressors x quantiles).}
#'     \item{beta_ols}{Matrix of per-panel OLS coefficients (panels x regressors).}
#'     \item{tau}{Quantile levels used.}
#'     \item{bw}{Bandwidth method used.}
#'     \item{n_panels}{Number of panel units.}
#'     \item{n_obs}{Total observations.}
#'     \item{k}{Number of regressors (excluding intercept).}
#'     \item{depvar}{Name of the dependent variable.}
#'     \item{indepvars}{Names of the independent variables.}
#'     \item{marginal}{List of marginal test results (if \code{marginal = TRUE}).}
#'   }
#'
#' @details
#' For each panel the quantile regression of \eqn{y} on a constant and the
#' \eqn{k} regressors is computed with \code{\link[quantreg]{rq.fit}}. Its
#' covariance matrix is the kernel estimate
#' \deqn{\hat V_i / T = \tau (1 - \tau) \hat\Gamma_i^{-1} \hat\Omega_i
#'   \hat\Gamma_i^{-1} / T, \quad
#'   \hat\Gamma_i = T^{-1} \sum_t K_h(\hat u_{it}) X_{it} X_{it}', \quad
#'   \hat\Omega_i = T^{-1} \sum_t X_{it} X_{it}'}
#' of Galvao et al. (2017, section 3) with a Gaussian kernel. The bandwidth
#' comes from \code{\link[quantreg]{bandwidth.rq}} and is put on the scale of
#' the residuals as in \code{summary.rq(se = "ker")} of the \pkg{quantreg}
#' package, so the matrix is the one that function returns.
#'
#' With \eqn{\hat V_i} restricted to the slopes and \eqn{\hat\beta_{MD}} the
#' average of the slopes weighted by \eqn{\hat V_i^{-1}},
#' \deqn{\hat S = \sum_i (\hat\beta_i - \hat\beta_{MD})'
#'   (\hat V_i / T)^{-1} (\hat\beta_i - \hat\beta_{MD}), \quad
#'   \hat D = \sqrt{N} (\hat S / N - k) / \sqrt{2k}.}
#' S-hat follows a chi-squared distribution with \eqn{k(N-1)} degrees of
#' freedom when \eqn{T \to \infty} with \eqn{N} fixed. D-hat is asymptotically
#' standard normal when both \eqn{N} and \eqn{T} tend to infinity. Both tests
#' reject for large values.
#'
#' The row for the mean applies the same two statistics to the OLS slopes of
#' each panel with the covariance matrix \eqn{s_i^2 (X_i'X_i)^{-1}} (Swamy,
#' 1970). The marginal tests use one slope at a time and its variance.
#'
#' The approximation needs a long time dimension, and it depends on the kernel
#' estimate of the density. In simulations of this function under the null
#' hypothesis (location model, normal errors, one chi-squared regressor,
#' \code{bw = "hallsheather"}, 240 samples per case, nominal level 5 percent)
#' S-hat rejected as follows.
#' \tabular{rrrrr}{
#'   N \tab T \tab \eqn{\tau = 0.25} \tab \eqn{\tau = 0.5} \tab \eqn{\tau = 0.9} \cr
#'   20 \tab 50 \tab 0.000 \tab 0.000 \tab 0.029 \cr
#'   20 \tab 100 \tab 0.000 \tab 0.000 \tab 0.129 \cr
#'   20 \tab 400 \tab 0.017 \tab 0.000 \tab 0.133 \cr
#'   100 \tab 100 \tab 0.000 \tab 0.000 \tab 0.275
#' }
#' So the test rejects too seldom at the central quantiles and too often in the
#' tails. With the true covariance matrices in place of the estimates the rates
#' were between 0.037 and 0.079. A rejection in the tails needs care when
#' \eqn{N} is not small relative to \eqn{T}.
#'
#' @references
#' Galvao, A.F., Juhl, T., Montes-Rojas, G. and Olmo, J. (2017).
#' Testing Slope Homogeneity in Quantile Regression Panel Data with an
#' Application to the Cross-Section of Stock Returns.
#' \emph{Journal of Financial Econometrics}, 16(2), 211--243.
#' \doi{10.1093/jjfinec/nbx016}
#'
#' Swamy, P.A.V.B. (1970). Efficient Inference in a Random Coefficient
#' Regression Model. \emph{Econometrica}, 38(2), 311--323.
#' \doi{10.2307/1913012}
#'
#' Bofinger, E. (1975). Estimation of a Density Function Using Order Statistics.
#' \emph{Australian Journal of Statistics}, 17(1), 1--7.
#'
#' Hall, P. and Sheather, S.J. (1988). On the Distribution of a Studentized
#' Quantile. \emph{Journal of the Royal Statistical Society Series B}, 50(3),
#' 381--391.
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' n <- 10; tt <- 50
#' dat <- data.frame(
#'   id   = rep(1:n, each = tt),
#'   time = rep(1:tt, times = n),
#'   y    = rnorm(n * tt),
#'   x1   = rnorm(n * tt),
#'   x2   = rnorm(n * tt)
#' )
#' res <- xtqsh(y ~ x1 + x2, data = dat, index = c("id", "time"),
#'              tau = c(0.25, 0.5, 0.75))
#' print(res)
#' summary(res)
#' }
#'
#' @export
xtqsh <- function(formula, data, index, tau,
                  bw = "hallsheather", marginal = FALSE) {

  ## ── Input validation ────────────────────────────────────────────────────
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula object.", call. = FALSE)
  }
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame.", call. = FALSE)
  }
  if (!is.character(index) || length(index) != 2) {
    stop("'index' must be a character vector of length 2: c('id_var', 'time_var').",
         call. = FALSE)
  }
  if (!all(index %in% names(data))) {
    stop("Variables specified in 'index' not found in 'data'.", call. = FALSE)
  }
  if (!is.numeric(tau) || any(tau <= 0) || any(tau >= 1)) {
    stop("'tau' must be a numeric vector with all elements strictly between 0 and 1.",
         call. = FALSE)
  }
  tau <- sort(unique(tau))
  bw  <- match.arg(bw, c("hallsheather", "bofinger"))

  ## ── Parse formula ───────────────────────────────────────────────────────
  mf      <- stats::model.frame(formula, data = data, na.action = stats::na.omit)
  depvar  <- names(mf)[1]
  indvars <- names(mf)[-1]
  k       <- length(indvars)
  ntau    <- length(tau)

  if (k < 1) {
    stop("At least one independent variable is required.", call. = FALSE)
  }

  ivar <- index[1]
  tvar <- index[2]

  ## ── Identify panels ─────────────────────────────────────────────────────
  panels    <- sort(unique(data[[ivar]]))
  n_panels  <- length(panels)

  if (n_panels < 2) {
    stop("At least 2 panel units are required.", call. = FALSE)
  }

  n_obs <- nrow(mf)

  ## Rows with missing values are not used; panels left with fewer than k + 2
  ## rows have no estimate. Both are reported.
  n_miss <- nrow(data) - n_obs
  if (n_miss > 0L) {
    warning(sprintf("%d row(s) with missing values were not used.", n_miss),
            call. = FALSE)
  }

  ## ── Per-panel estimation ─────────────────────────────────────────────────
  # beta_all[i, j, q] = slope j of panel i at quantile tau[q];
  # V_all[[q]][[i]] and V_ols[[i]] = covariance matrices of the slopes
  beta_all     <- array(NA_real_, dim = c(n_panels, k, ntau))
  beta_ols_all <- matrix(NA_real_, nrow = n_panels, ncol = k)
  V_all        <- rep(list(vector("list", n_panels)), ntau)
  V_ols        <- vector("list", n_panels)
  valid_vec    <- logical(n_panels)

  for (pi in seq_along(panels)) {
    sub_data <- data[which(data[[ivar]] == panels[pi]), , drop = FALSE]
    sub_mf   <- stats::model.frame(formula, data = sub_data,
                                   na.action = stats::na.omit)
    if (nrow(sub_mf) < k + 2) next
    Y_i <- sub_mf[[1]]
    X_i <- as.matrix(sub_mf[, -1, drop = FALSE])

    ols  <- tryCatch(.ols_fit(Y_i, X_i), error = function(e) NULL)
    fits <- lapply(tau, function(tt)
      tryCatch(.qr_fit(Y_i, X_i, tt, bw), error = function(e) NULL))
    if (is.null(ols) || any(vapply(fits, is.null, logical(1)))) next

    beta_ols_all[pi, ] <- ols$coef
    V_ols[[pi]]        <- ols$V
    for (qi in seq_along(tau)) {
      beta_all[pi, , qi] <- fits[[qi]]$coef
      V_all[[qi]][[pi]]  <- fits[[qi]]$V
    }
    valid_vec[pi] <- TRUE
  }

  valid_panels <- sum(valid_vec)
  if (valid_panels < 2) {
    stop("Fewer than 2 panels produced valid QR estimates.", call. = FALSE)
  }

  if (valid_panels < n_panels) {
    warning(sprintf("%d panel(s) have no estimate (fewer than %d usable rows, or a failed fit) and are not in the test: %s",
                    n_panels - valid_panels, k + 2L,
                    paste(utils::head(panels[!valid_vec], 10L), collapse = ", ")),
            call. = FALSE)
  }

  ## ── Compute S-hat and D-hat for each quantile ───────────────────────────
  S_vec    <- numeric(ntau)
  D_vec    <- numeric(ntau)
  pval_S   <- numeric(ntau)
  pval_D   <- numeric(ntau)
  beta_md  <- matrix(NA_real_, nrow = ntau, ncol = k)
  beta_md_se <- matrix(NA_real_, nrow = ntau, ncol = k)

  slopes <- function(qi) matrix(beta_all[valid_vec, , qi], ncol = k)

  for (qi in seq_along(tau)) {
    res <- .swamy_test(slopes(qi), V_all[[qi]][valid_vec])
    S_vec[qi]        <- res$S
    D_vec[qi]        <- res$D
    pval_S[qi]       <- res$pval_S
    pval_D[qi]       <- res$pval_D
    beta_md[qi, ]    <- res$beta_md
    beta_md_se[qi, ] <- res$beta_md_se
  }

  ## ── OLS (mean) joint test ───────────────────────────────────────────────
  ols_res <- .swamy_test(beta_ols_all[valid_vec, , drop = FALSE],
                         V_ols[valid_vec])

  ## ── Marginal tests ───────────────────────────────────────────────────────
  marginal_res <- NULL
  if (marginal) {
    marginal_res <- lapply(seq_len(k), function(j) {
      r <- lapply(seq_along(tau), function(qi)
        .swamy_test(slopes(qi)[, j, drop = FALSE],
                    lapply(V_all[[qi]][valid_vec],
                           function(V) V[j, j, drop = FALSE])))
      pick <- function(what) vapply(r, function(z) z[[what]], numeric(1))
      list(S = pick("S"), D = pick("D"),
           pval_S = pick("pval_S"), pval_D = pick("pval_D"))
    })
    names(marginal_res) <- indvars
  }

  ## ── Assemble output ──────────────────────────────────────────────────────
  colnames(beta_md)    <- indvars
  colnames(beta_md_se) <- indvars
  rownames(beta_md)    <- paste0("tau=", tau)
  rownames(beta_md_se) <- paste0("tau=", tau)

  out <- list(
    S           = S_vec,
    D           = D_vec,
    pval_S      = pval_S,
    pval_D      = pval_D,
    S_ols       = ols_res$S,
    D_ols       = ols_res$D,
    pval_S_ols  = ols_res$pval_S,
    pval_D_ols  = ols_res$pval_D,
    beta_md     = beta_md,
    beta_md_se  = beta_md_se,
    beta_all    = beta_all,
    beta_ols    = beta_ols_all,
    tau         = tau,
    bw          = bw,
    n_panels    = valid_panels,
    n_obs       = n_obs,
    k           = k,
    depvar      = depvar,
    indepvars   = indvars,
    marginal    = marginal_res
  )
  class(out) <- "xtqsh"
  out
}


## ── Internal: slopes of one panel and their covariance matrix ────────────
#' @keywords internal
#' @noRd
.qr_fit <- function(y, X, tau, bw = "hallsheather") {
  Xm <- cbind(1, X)
  n  <- length(y)
  p  <- ncol(Xm)
  ## A quantile regression need not have a unique solution; the one returned is
  ## a solution, so that message is dropped and any other is kept.
  fit <- withCallingHandlers(
    quantreg::rq.fit(Xm, y, tau = tau, method = "br"),
    warning = function(w)
      if (grepl("nonunique", conditionMessage(w))) invokeRestart("muffleWarning")
  )
  u <- as.numeric(y - Xm %*% fit$coefficients)

  ## Powell kernel covariance matrix, as in quantreg::summary.rq(se = "ker")
  h <- quantreg::bandwidth.rq(tau, n, hs = (bw == "hallsheather"))
  while (tau - h < 0 || tau + h > 1) h <- h / 2
  iqr <- as.numeric(diff(stats::quantile(u, c(0.25, 0.75))))
  h <- (stats::qnorm(tau + h) - stats::qnorm(tau - h)) *
    min(stats::sd(u), iqr / 1.34)
  if (!is.finite(h) || h <= 0) stop("zero bandwidth")
  f <- stats::dnorm(u / h) / h
  G <- chol2inv(chol(crossprod(sqrt(f) * Xm)))
  V <- tau * (1 - tau) * G %*% crossprod(Xm) %*% G
  .slopes(fit$coefficients, V)
}

#' @keywords internal
#' @noRd
.ols_fit <- function(y, X) {
  Xm  <- cbind(1, X)
  fit <- stats::lm.fit(Xm, y)
  if (fit$rank < ncol(Xm)) stop("collinear regressors")
  s2  <- sum(fit$residuals^2) / fit$df.residual
  .slopes(fit$coefficients, s2 * chol2inv(chol(crossprod(Xm))))
}

## Drop the intercept; stop when the covariance matrix cannot be inverted
#' @keywords internal
#' @noRd
.slopes <- function(coef, V) {
  V <- V[-1, -1, drop = FALSE]
  if (!all(is.finite(coef)) || !all(is.finite(V))) stop("no estimate")
  chol(V)
  list(coef = as.numeric(coef[-1]), V = V)
}


## ── Test statistic computation ───────────────────────────────────────────
## b: N x k matrix of slopes; V: list of N covariance matrices of the slopes
## (already divided by T). Galvao et al. (2017), eq. (2.4) and the two
## statistics that follow it.
#' @keywords internal
#' @noRd
.swamy_test <- function(b, V) {
  N <- nrow(b)
  k <- ncol(b)
  W  <- lapply(V, function(v) chol2inv(chol(v)))
  A  <- chol2inv(chol(Reduce(`+`, W)))
  md <- as.numeric(A %*% Reduce(`+`, lapply(seq_len(N), function(i) W[[i]] %*% b[i, ])))
  S  <- sum(vapply(seq_len(N), function(i) {
    d <- b[i, ] - md
    sum(d * (W[[i]] %*% d))
  }, numeric(1)))
  D  <- sqrt(N) * (S / N - k) / sqrt(2 * k)
  list(S = S, D = D,
       pval_S = stats::pchisq(S, df = k * (N - 1), lower.tail = FALSE),
       pval_D = stats::pnorm(D, lower.tail = FALSE),
       beta_md = md, beta_md_se = sqrt(diag(A)))
}


## ── S3 methods ───────────────────────────────────────────────────────────

#' Print method for xtqsh objects
#'
#' @param x An object of class \code{"xtqsh"}.
#' @param ... Additional arguments (ignored).
#' @return Invisibly returns \code{x}.
#' @export
print.xtqsh <- function(x, ...) {
  cat("\n")
  cat(strrep("-", 70), "\n")
  cat("  Quantile Regression Slope Homogeneity Test\n")
  cat("  Galvao, Juhl, Montes-Rojas and Olmo (2017)\n")
  cat(strrep("-", 70), "\n")
  cat(sprintf("  Dep. variable : %s\n", x$depvar))
  cat(sprintf("  Covariates    : %s\n", paste(x$indepvars, collapse = ", ")))
  cat(sprintf("  Observations  : %d\n", x$n_obs))
  cat(sprintf("  Panels (valid): %d\n", x$n_panels))
  cat(sprintf("  Quantiles     : %s\n", paste(x$tau, collapse = ", ")))
  cat(sprintf("  Bandwidth     : %s\n", x$bw))
  cat(strrep("-", 70), "\n\n")

  cat("  Joint Slope Homogeneity Test\n")
  cat(strrep("-", 70), "\n")
  cat(sprintf("  %-10s  %12s  %10s  %12s  %10s\n",
              "Quantile", "S-hat", "p(S)", "D-hat", "p(D)"))
  cat(strrep("-", 70), "\n")

  cat(sprintf("  %-10s  %12.4f  %10.4f  %12.4f  %10.4f  %s\n",
              "Mean(OLS)", x$S_ols, x$pval_S_ols,
              x$D_ols, x$pval_D_ols,
              .stars(x$pval_D_ols)))

  for (i in seq_along(x$tau)) {
    cat(sprintf("  tau=%-6.2f  %12.4f  %10.4f  %12.4f  %10.4f  %s\n",
                x$tau[i], x$S[i], x$pval_S[i],
                x$D[i], x$pval_D[i],
                .stars(x$pval_D[i])))
  }
  cat(strrep("-", 70), "\n")
  cat("  *** p<0.01, ** p<0.05, * p<0.10\n\n")

  invisible(x)
}


#' Summary method for xtqsh objects
#'
#' @param object An object of class \code{"xtqsh"}.
#' @param ... Additional arguments (ignored).
#' @return Invisibly returns \code{object}.
#' @export
summary.xtqsh <- function(object, ...) {
  print(object, ...)

  cat("  Minimum Distance QR Estimates\n")
  cat(strrep("-", 70), "\n")
  print(round(object$beta_md, 4))
  cat("  Standard errors:\n")
  print(round(object$beta_md_se, 4))
  cat("\n")

  if (!is.null(object$marginal)) {
    cat("  Marginal Slope Homogeneity Tests\n")
    cat(strrep("-", 70), "\n")
    for (vname in names(object$marginal)) {
      cat(sprintf("  Variable: %s\n", vname))
      mr <- object$marginal[[vname]]
      for (i in seq_along(object$tau)) {
        cat(sprintf("    tau=%.2f  S=%.4f  p(S)=%.4f  D=%.4f  p(D)=%.4f  %s\n",
                    object$tau[i], mr$S[i], mr$pval_S[i],
                    mr$D[i], mr$pval_D[i], .stars(mr$pval_D[i])))
      }
    }
  }

  invisible(object)
}


#' @keywords internal
.stars <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.01) return("***")
  if (p < 0.05) return("**")
  if (p < 0.10) return("*")
  return("")
}

