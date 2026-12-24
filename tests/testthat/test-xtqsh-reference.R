panel <- function(seed = 11, n = 8, tt = 60, scale = 1) {
  set.seed(seed)
  d <- data.frame(id = rep(1:n, each = tt), time = rep(1:tt, n))
  d$x1 <- rchisq(n * tt, 3)
  d$x2 <- 0.6 * d$x1 + rnorm(n * tt)
  d$y  <- scale * (d$id + d$x1 - d$x2 + rnorm(n * tt))
  d
}

# The two statistics written out from quantreg objects
by_hand <- function(d, tau, hs, keep = 1:2) {
  fits <- lapply(split(d, d$id), function(s) suppressWarnings(
    summary(quantreg::rq(y ~ x1 + x2, tau = tau, data = s),
            se = "ker", hs = hs, covariance = TRUE)))
  b <- lapply(fits, function(f) f$coefficients[-1, 1][keep])
  W <- lapply(fits, function(f) solve(f$cov[-1, -1][keep, keep]))
  A <- solve(Reduce(`+`, W))
  m <- A %*% Reduce(`+`, Map(`%*%`, W, b))
  S <- sum(mapply(function(w, bi) t(bi - m) %*% w %*% (bi - m), W, b))
  k <- length(keep)
  list(S = S, D = sqrt(length(b)) * (S / length(b) - k) / sqrt(2 * k),
       md = as.numeric(m), se = as.numeric(sqrt(diag(A))))
}

test_that("S-hat, D-hat and the MD estimates agree with quantreg", {
  d <- panel()
  for (bw in c("hallsheather", "bofinger")) {
    r <- xtqsh(y ~ x1 + x2, d, c("id", "time"), tau = c(0.1, 0.5, 0.8),
               bw = bw, marginal = TRUE)
    for (q in 1:3) {
      h <- by_hand(d, r$tau[q], bw == "hallsheather")
      expect_equal(r$S[q], h$S, tolerance = 1e-8)
      expect_equal(r$D[q], h$D, tolerance = 1e-8)
      expect_equal(unname(r$beta_md[q, ]), h$md, tolerance = 1e-8)
      expect_equal(unname(r$beta_md_se[q, ]), h$se, tolerance = 1e-8)
      expect_equal(r$pval_S[q], 1 - pchisq(h$S, 2 * 7), tolerance = 1e-8)
      expect_equal(r$pval_D[q], 1 - pnorm(h$D), tolerance = 1e-8)
      m <- by_hand(d, r$tau[q], bw == "hallsheather", keep = 2)
      expect_equal(r$marginal$x2$S[q], m$S, tolerance = 1e-8)
    }
  }
})

test_that("the row for the mean is the Swamy statistic of the OLS slopes", {
  d <- panel()
  r <- xtqsh(y ~ x1 + x2, d, c("id", "time"), tau = 0.5)
  f <- lapply(split(d, d$id), function(s) lm(y ~ x1 + x2, s))
  W <- lapply(f, function(m) solve(vcov(m)[-1, -1]))
  b <- lapply(f, function(m) coef(m)[-1])
  m <- solve(Reduce(`+`, W), Reduce(`+`, Map(`%*%`, W, b)))
  S <- sum(mapply(function(w, bi) t(bi - m) %*% w %*% (bi - m), W, b))
  expect_equal(r$S_ols, S)
  expect_equal(r$pval_S_ols, 1 - pchisq(S, 14))
})

test_that("the statistics do not depend on units or on the choice of regressors", {
  d <- panel()
  a <- xtqsh(y ~ x1 + x2, d, c("id", "time"), tau = c(0.3, 0.5))
  e <- d
  e$y <- 1000 * d$y
  e$x1 <- d$x1 / 50
  b <- xtqsh(y ~ x1 + x2, e, c("id", "time"), tau = c(0.3, 0.5))
  expect_equal(a$S, b$S, tolerance = 1e-6)
  expect_equal(a$S_ols, b$S_ols, tolerance = 1e-6)
  e <- d
  e$x2 <- d$x1 + d$x2
  b <- xtqsh(y ~ x1 + x2, e, c("id", "time"), tau = c(0.3, 0.5))
  expect_equal(a$S, b$S, tolerance = 1e-6)
  expect_equal(a$S_ols, b$S_ols, tolerance = 1e-6)
})

test_that("different slopes are detected", {
  d <- panel()
  d$y <- d$y + d$x1 * d$id / 4
  r <- xtqsh(y ~ x1 + x2, d, c("id", "time"), tau = 0.5)
  expect_lt(r$pval_S, 0.001)
  expect_lt(r$pval_S_ols, 0.001)
})

test_that("a panel without a covariance matrix is left out with a warning", {
  d <- panel()
  d$x1[d$id == 3] <- 1
  expect_warning(r <- xtqsh(y ~ x1 + x2, d, c("id", "time"), tau = 0.5),
                 "not in the test: 3")
  expect_equal(r$S, xtqsh(y ~ x1 + x2, d[d$id != 3, ], c("id", "time"), tau = 0.5)$S)
})
