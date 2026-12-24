make_panel <- function(N = 8, T = 40, seed = 11) {
  set.seed(seed)
  d <- data.frame(id = rep(seq_len(N), each = T), time = rep(seq_len(T), N))
  d$x <- exp(rnorm(N * T, sd = 0.4))
  d$w <- rnorm(N * T)
  e <- rnorm(N * T, sd = 0.3)
  d$y <- 5
  for (r in which(d$time > 1)) {
    d$y[r] <- 2 + 0.5 * d$y[r - 1] + 0.4 * d$x[r] + 0.2 * d$w[r] + e[r]
  }
  d
}
fit_cs <- function(d, f = y ~ w | x, ...) {
  xtcspqardl(f, d, "id", "time", estimator = "cspqardl", cr_lags = 1, ...)
}

test_that("a transformed term stops, and the logged columns are estimated", {
  d <- make_panel()
  expect_error(xtcspqardl(log(y) ~ log(x), d, "id", "time"), "log\\(y\\)|log\\(x\\)")
  expect_error(xtcspqardl(y ~ x * w, d, "id", "time"), "not a variable name")
  expect_error(xtcspqardl(y ~ x - 1, d, "id", "time"), "not a variable name")
  expect_error(fit_cs(d, y ~ w | log(x)), "not a variable name")
  d$ly <- log(d$y)
  d$lx <- log(d$x)
  a <- xtcspqardl(ly ~ lx, d, "id", "time")
  b <- xtcspqardl(y ~ x, d, "id", "time")
  expect_false(isTRUE(all.equal(unname(a$long_run[[1]][1]), unname(b$long_run[[1]][1]))))
})

test_that("a long formula with | is read completely", {
  f <- dependent_variable_name ~ first_regressor_name + second_regressor_name +
    third_regressor_name | long_run_variable_one + long_run_variable_two
  p <- xtcspqardl:::parse_formula(f)
  expect_length(p$sr_vars, 3)
  expect_equal(p$lr_vars, c("long_run_variable_one", "long_run_variable_two"))
})

test_that("lags do not cross a gap in time", {
  x <- c(1, 2, 4, 5, 10, 20, 30)
  id <- c(1, 1, 1, 1, 2, 2, 2)
  tm <- c(2001, 2002, 2004, 2005, 2001, 2002, 2003)
  expect_equal(panel_lag(x, id, 1, tm), c(NA, 1, NA, 4, NA, 10, 20))
  expect_equal(panel_lag(x, id, 2, tm), c(NA, NA, 2, NA, NA, NA, 10))
  expect_equal(panel_diff(x, id, tm), c(NA, 1, NA, 1, NA, 10, 10))
  # five-year steps and month starts are consecutive periods
  expect_equal(time_index(c(2000, 2005, 2010)), 1:3)
  expect_equal(time_index(as.Date(c("2020-01-01", "2020-02-01", "2020-03-01"))), 1:3)
})

test_that("a deleted year equals a year with missing values", {
  d <- make_panel()
  k <- which(d$id == 3 & d$time == 20)
  gap <- d[-k, ]
  miss <- d
  miss[k, c("y", "x")] <- NA
  expect_warning(a <- xtcspqardl(y ~ x, gap, "id", "time", cr_lags = 0), "gaps")
  expect_warning(b <- xtcspqardl(y ~ x, miss, "id", "time", cr_lags = 0), "missing values")
  expect_equal(a$coefficients, b$coefficients)

  # unit 3 agrees with a regression on rows whose previous year is observed
  g <- gap
  for (v in c("y", "x")) g[[paste0("m_", v)]] <- ave(g[[v]], g$time)
  g <- g[g$id == 3, ]
  g$l <- g$y[match(g$time - 1, g$time)]
  ref <- quantreg::rq(y ~ l + x + m_y + m_x, data = g, tau = 0.5)
  expect_equal(a$individual$lambda[3, 1], unname(coef(ref)["l"]))
})

test_that("options that were not implemented stop", {
  d <- make_panel()
  expect_error(xtcspqardl(y ~ x, d, "id", "time", estimator = "qccepmg"), "not implemented")
  expect_error(fit_cs(d, model = "pmg"), "not implemented")
  expect_error(fit_cs(d, model = "dfe"), "not implemented")
  expect_equal(fit_cs(d)$model, "mg")
})

test_that("q adds lags of the short-run regressors", {
  d <- make_panel()
  a <- fit_cs(d)
  b <- fit_cs(d, q = 2)
  expect_equal(a$coefficients, fit_cs(d, q = 0)$coefficients)
  expect_false(isTRUE(all.equal(a$coefficients, b$coefficients)))
  g <- d
  for (v in c("y", "w")) {
    g[[paste0("m_", v)]] <- ave(g[[v]], g$time)
    g[[paste0("lm_", v)]] <- ave(g[[paste0("m_", v)]], g$id, FUN = function(z) c(NA, z[-length(z)]))
  }
  g <- g[g$id == 2, ]
  l <- function(z, k) c(rep(NA, k), z[seq_len(length(z) - k)])
  ref <- quantreg::rq(y ~ l(y, 1) + w + x + m_y + m_w + lm_y + lm_w + l(w, 1) + l(w, 2),
                      data = g, tau = 0.5)
  expect_equal(1 + b$individual$rho[2, 1], unname(coef(ref)[2]))
  expect_equal(unname(b$individual$sr_lags[2, , 1]), unname(coef(ref)[9:10]))
  expect_error(fit_cs(d, q = -1), "'q'")
  expect_error(fit_cs(d, q = c(1, 1)), "'q'")
})

test_that("a panel with repeated or missing identifiers stops", {
  d <- make_panel()
  expect_error(xtcspqardl(y ~ x, rbind(d, d[5, ]), "id", "time"), "more than once")
  d$time[4] <- NA
  expect_error(xtcspqardl(y ~ x, d, "id", "time"), "missing values")
})
