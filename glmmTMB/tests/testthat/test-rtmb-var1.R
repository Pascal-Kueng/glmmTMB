## Tests for the RTMB var1() (latent VAR(1)) covariance structure

context("RTMB var1() covariance structure")

skip_if_not_installed("RTMB")

n_days <- 6
n_dyads <- 40

## A as stored in theta: after the three covariance parameters, by rows
get_A <- function(theta) matrix(theta[4:7], 2, byrow = TRUE)

## Covariance of all states of one dyad: Cov(u_t, u_s) = A^(t - s) Gamma, t >= s
states_cov <- function(theta) {
  sd <- exp(theta[1:2])
  rho <- theta[3] / sqrt(1 + theta[3]^2)
  Gamma <- outer(sd, sd) * matrix(c(1, rho, rho, 1), 2)
  rows <- function(day) 2 * day - 1:0
  Sigma <- matrix(0, 2 * n_days, 2 * n_days)
  for (s in 1:n_days) {
    lagged_cov <- Gamma
    for (t in s:n_days) {
      Sigma[rows(t), rows(s)] <- lagged_cov
      Sigma[rows(s), rows(t)] <- t(lagged_cov)
      lagged_cov <- get_A(theta) %*% lagged_cov
    }
  }
  return(Sigma)
}

## Two states (female, male) per dyad and day, with an asymmetric A
set.seed(7002)
theta <- c(log(c(1.2, 1)), 0.5, 0.5, 0.1, 0.3, 0.3)
u <- t(chol(states_cov(theta))) %*% matrix(rnorm(2 * n_days * n_dyads), 2 * n_days)
var1_data <- expand.grid(role = factor(c("female", "male")),
                         day_f = factor(1:n_days),
                         dyad = factor(1:n_dyads))
var1_data$female <- as.numeric(var1_data$role == "female")
var1_data$male <- 1 - var1_data$female
var1_data$diff <- var1_data$female - var1_data$male
var1_data$y <- as.vector(u)

## nlminb() can try a non-stationary A on the way, which gives a NaN warning
fit_var1 <- function(formula, ...) {
  control <- glmmTMBControl(use_rtmb = TRUE,
                            zerodisp_val = log(1e-3 * sd(var1_data$y)))
  suppressWarnings(
    glmmTMB(formula, data = var1_data, dispformula = ~0, control = control, ...)
  )
}
f_var1 <- y ~ 0 + female + male + var1(0 + role:day_f | dyad)

test_that("var1() density matches the dense multivariate normal density", {
  R <- chol(states_cov(theta))
  z <- backsolve(R, u, transpose = TRUE)
  nll_dense <- n_dyads * sum(log(diag(R))) - sum(dnorm(z, log = TRUE))

  term <- list(nStates = 2, blockSize = 2 * n_days, blockReps = n_dyads)
  nll <- function(theta) glmmTMB:::var1_nll(as.vector(u), theta, term)$nll
  expect_equal(nll(theta), nll_dense)
  expect_equal(RTMB::MakeTape(nll, theta)(theta), nll_dense)
})

test_that("exchangeable var1() matches ar1() terms for the sum and difference", {
  skip_on_cran()
  ## equal variances, A[1, 1] = A[2, 2] and A[1, 2] = A[2, 1]
  m1 <- fit_var1(f_var1, map = list(theta = factor(c(1, 1, 2, 3, 4, 4, 3))))
  m2 <- fit_var1(y ~ 0 + female + male + ar1(0 + day_f | dyad) +
                   ar1(0 + diff:day_f | dyad))
  expect_equal(c(logLik(m1)), c(logLik(m2)), tolerance = 1e-4, scale = 1)
})

test_that("var1() stops for terms and priors it does not support", {
  expect_error(fit_var1(y ~ var1(0 + role * day_f | dyad)), "var1() expects",
               fixed = TRUE)
  expect_error(fit_var1(y ~ var1(1 + role:day_f | dyad)), "var1() expects",
               fixed = TRUE)
  sd_prior <- data.frame(prior = "normal(0, 1)", class = "theta_sd", coef = "")
  expect_error(fit_var1(f_var1, priors = sd_prior), "can't do sd/cor priors",
               fixed = TRUE)
})

test_that("simulate() draws var1() states with the fitted covariance", {
  skip_on_cran()
  m <- fit_var1(f_var1)
  par <- m$fit$parfull
  set.seed(7003)
  b <- replicate(200, m$obj$simulate(par, complete = TRUE)$b)
  dim(b) <- c(2 * n_days, n_dyads * 200)
  expect_equal(cov(t(b)), states_cov(getME(m, "theta")), tolerance = 0.06,
               scale = 1)

  b_fit <- unname(getME(m, "b"))
  set_simcodes(m$obj, "zero")
  expect_equal(m$obj$simulate(par, complete = TRUE)$b, 0 * b_fit)
  set_simcodes(m$obj, "fix")
  expect_equal(m$obj$simulate(par, complete = TRUE)$b, b_fit)
})

test_that("predict() forecasts a new day from the last one", {
  skip_on_cran()
  ## predict() must rebuild the model with RTMB even when TMB is the default
  local_useRTMB(FALSE)
  m <- fit_var1(f_var1)
  new_day <- subset(var1_data, dyad == "1" & day_f == "6")
  new_day$day_f <- factor("7", levels = 1:7)
  u_6 <- getME(m, "b")[2 * n_days - 1:0]
  expect_equal(predict(m, newdata = new_day, allow.new.levels = TRUE),
               as.vector(fixef(m)$cond + get_A(getME(m, "theta")) %*% u_6),
               tolerance = 1e-6)
  expect_false(glmmTMB::useRTMB())
})
