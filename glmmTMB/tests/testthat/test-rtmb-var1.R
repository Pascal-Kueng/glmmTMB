## Tests for the RTMB var1() (latent VAR(1)) covariance structure

context("RTMB var1() covariance structure")

skip_if_not_installed("RTMB")

test_that("var1() density matches the dense multivariate normal density", {
  set.seed(7001)
  n_times <- 5
  n_groups <- 3
  ## theta: log-SDs and correlation parameter of Q, then A by rows
  theta <- c(log(c(0.8, 1.2)), 0.5, runif(4, -0.4, 0.4))
  sd <- exp(theta[1:2])
  r <- theta[3] / sqrt(1 + theta[3]^2)
  Q <- diag(sd) %*% matrix(c(1, r, r, 1), 2) %*% diag(sd)
  A <- matrix(theta[4:7], 2, byrow = TRUE)
  G0 <- Q ## stationary covariance, G0 = A G0 A' + Q
  for (i in 1:500) G0 <- A %*% G0 %*% t(A) + Q

  ## Cov(u_s, u_t) = A^(s - t) G0 for s >= t, with the two states of each
  ## time point next to each other
  A_pow <- function(h) Reduce(`%*%`, rep(list(A), h), diag(2))
  idx <- function(t) 2 * t - 1:0
  S <- matrix(0, 2 * n_times, 2 * n_times)
  for (s in 1:n_times) for (t in 1:n_times) {
    S[idx(s), idx(t)] <- if (s >= t) A_pow(s - t) %*% G0 else
      t(A_pow(t - s) %*% G0)
  }
  u <- matrix(rnorm(2 * n_times * n_groups), 2 * n_times)
  R <- chol(S)
  z <- backsolve(R, u, transpose = TRUE)
  nll_dense <- n_groups * sum(log(diag(R))) - sum(dnorm(z, log = TRUE))

  term <- list(k = 2, blockSize = 2 * n_times, blockReps = n_groups)
  nll <- function(th) glmmTMB:::var1_nll(as.vector(u), th, term)$nll
  expect_equal(nll(theta), nll_dense, tolerance = 1e-8)
  ## the same on an RTMB tape, where matrix() and kronecker() see AD values
  expect_equal(RTMB::MakeTape(nll, theta)(theta), nll_dense, tolerance = 1e-8)
})

## Simulated dyads: two states (female, male) per dyad and day
set.seed(7002)
n_dyads <- 40
n_days <- 6
var1_data <- expand.grid(role = factor(c("female", "male")),
                         day_f = factor(1:n_days),
                         dyad = factor(1:n_dyads))
var1_data$female <- as.numeric(var1_data$role == "female")
var1_data$male <- 1 - var1_data$female
var1_data$diff <- var1_data$female - var1_data$male
A <- matrix(c(0.5, 0.1, 0.3, 0.3), 2, byrow = TRUE)
L <- t(chol(matrix(c(1, 0.3, 0.3, 0.8), 2)))
u <- array(0, c(2, n_days, n_dyads))
u_t <- matrix(0, 2, n_dyads)
for (t in -50:n_days) { ## burn-in from 0 towards the stationary distribution
  u_t <- A %*% u_t + L %*% matrix(rnorm(2 * n_dyads), 2)
  if (t > 0) u[, t, ] <- u_t
}
var1_data$y <- as.vector(u)

fit_var1 <- function(formula, ...) {
  glmmTMB(formula, data = var1_data, dispformula = ~0, ...,
          control = glmmTMBControl(use_rtmb = TRUE,
                                   zerodisp_val = log(1e-3 * sd(var1_data$y))))
}
f_var1 <- y ~ 0 + female + male + var1(0 + role:day_f | dyad)

test_that("var1() with diagonal A and Q matches two ar1() terms", {
  skip_on_cran()
  ## fix the Q correlation and A[1, 2], A[2, 1] at 0
  m1 <- fit_var1(f_var1, map = list(theta = factor(c(1, 2, NA, 3, NA, NA, 4))))
  m2 <- fit_var1(y ~ 0 + female + male + ar1(0 + female:day_f | dyad) +
                   ar1(0 + male:day_f | dyad))
  expect_equal(as.numeric(logLik(m1)), as.numeric(logLik(m2)),
               tolerance = 1e-4, scale = 1)
})

test_that("exchangeable var1() matches ar1() terms for the sum and difference", {
  skip_on_cran()
  ## equal Q variances, A[1, 1] = A[2, 2], A[1, 2] = A[2, 1]. nlminb tries a
  ## non-stationary A on the way ("NA/NaN function evaluation")
  m1 <- suppressWarnings(
    fit_var1(f_var1, map = list(theta = factor(c(1, 1, 2, 3, 4, 4, 3))))
  )
  m2 <- fit_var1(y ~ 0 + female + male + ar1(0 + day_f | dyad) +
                   ar1(0 + diff:day_f | dyad))
  expect_equal(as.numeric(logLik(m1)), as.numeric(logLik(m2)),
               tolerance = 1e-4, scale = 1)
})

test_that("var1() rejects terms other than 0 + f:time", {
  expect_error(fit_var1(y ~ var1(0 + role * day_f | dyad)), "var1\\(\\) expects")
})

test_that("simulate() draws var1() states from the fitted VAR(1)", {
  skip_on_cran()
  m <- fit_var1(f_var1)
  expect_equal(dim(simulate(m, nsim = 2)), c(nrow(var1_data), 2))

  th <- getME(m, "theta")
  r <- th[3] / sqrt(1 + th[3]^2)
  Q <- diag(exp(th[1:2])) %*% matrix(c(1, r, r, 1), 2) %*% diag(exp(th[1:2]))
  A <- matrix(th[4:7], 2, byrow = TRUE)
  G0 <- matrix(solve(diag(4) - kronecker(A, A), as.vector(Q)), 2)

  ## 200 simulations of the states at the fitted parameters, as
  ## state x day x (dyad, simulation)
  par <- m$fit$parfull
  set.seed(7003)
  b <- replicate(200, m$obj$simulate(par, complete = TRUE)$b)
  dim(b) <- c(2, n_days, n_dyads * 200)
  u_prev <- t(matrix(b[, -n_days, ], 2))
  u_next <- t(matrix(b[, -1, ], 2))
  A_sim <- t(solve(crossprod(u_prev), crossprod(u_prev, u_next)))
  expect_equal(A_sim, A, tolerance = 0.03, scale = 1)
  expect_equal(cov(u_next - u_prev %*% t(A_sim)), Q, tolerance = 0.02,
               scale = 1)
  expect_equal(cov(t(b[, 1, ])), G0, tolerance = 0.1, scale = 1)

  b_fit <- unname(getME(m, "b"))
  set_simcodes(m$obj, "zero")
  expect_equal(m$obj$simulate(par, complete = TRUE)$b, 0 * b_fit)
  set_simcodes(m$obj, "fix")
  expect_equal(m$obj$simulate(par, complete = TRUE)$b, b_fit)
})

test_that("predict() works for var1() and forecasts a new day from the last one", {
  skip_on_cran()
  ## predict() must rebuild the model with RTMB even when TMB is the default
  local_useRTMB(FALSE)
  m <- fit_var1(f_var1)
  beta <- fixef(m)$cond
  expect_equal(predict(m, re.form = NA), as.vector(getME(m, "X") %*% beta))
  expect_false(glmmTMB::useRTMB())

  ## day 7 is new and unobserved, so its states are A u_6 for dyad 1
  A <- matrix(getME(m, "theta")[4:7], 2, byrow = TRUE)
  u_6 <- getME(m, "b")[2 * n_days - 1:0]
  new_day <- subset(var1_data, dyad == "1" & day_f == "6")
  new_day$day_f <- factor("7", levels = c(levels(var1_data$day_f), "7"))
  expect_equal(predict(m, newdata = new_day, allow.new.levels = TRUE),
               as.vector(beta + A %*% u_6), tolerance = 1e-6)
})
