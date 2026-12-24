make <- function() {
  set.seed(3)
  d <- data.frame(id = rep(1:6, each = 30), time = rep(1:30, 6), x = rnorm(180))
  d$y <- 1 + d$x + rnorm(180)
  d
}

test_that("the chosen bandwidth is used", {
  d <- make()
  a <- xtqsh(y ~ x, d, c("id", "time"), tau = 0.5)
  b <- xtqsh(y ~ x, d, c("id", "time"), tau = 0.5, bw = "bofinger")
  expect_false(isTRUE(all.equal(a$S, b$S)))
  # standard error of panel 1 by hand with the Bofinger bandwidth
  s <- d[d$id == 1, ]
  f <- paneltests:::.qr_fit(s$y, as.matrix(s["x"]), 0.5, "bofinger")
  X <- cbind(1, s$x)
  u <- s$y - X %*% paneltests:::.qr_irls(s$y, X, 0.5)
  h <- 30^(-1 / 5) * (4.5 * dnorm(0)^4)^(1 / 5)
  fh <- mean(dnorm(u / h) / h)
  J <- solve(crossprod(X) / 30)
  V <- 0.25 / (30 * fh^2) * J %*% crossprod(X) %*% J
  expect_equal(unname(f$se), sqrt(V[2, 2]))
})

test_that("rows and panels that are not used are reported", {
  d <- make()
  d$y[5] <- NA
  expect_warning(a <- xtqsh(y ~ x, d, c("id", "time"), tau = 0.5), "1 row\\(s\\)")
  expect_equal(a$S, xtqsh(y ~ x, d[-5, ], c("id", "time"), tau = 0.5)$S)
  short <- d[!(d$id == 2 & d$time > 2) & !is.na(d$y), ]
  expect_warning(xtqsh(y ~ x, short, c("id", "time"), tau = 0.5), "not in the test: 2")
})

test_that("xtmispanel prints the installed version", {
  d <- make()
  d$y[5] <- NA
  expect_message(xtmispanel(d, "y", index = c("id", "time")),
                 as.character(utils::packageVersion("paneltests")), fixed = TRUE)
})
