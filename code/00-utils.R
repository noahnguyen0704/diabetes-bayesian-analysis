# 00-utils.R
# Custom functions shared by the analysis scripts.
# Source this at the top of every script: source(here::here("code", "00-utils.R"))

library(here)

# ---- Paths -------------------------------------------------------------------

raw_csv <- here("data", "data-raw", "diabetes_binary_health_indicators_BRFSS2015.csv")

path_input <- function(...) here("data", "data-input", ...)
path_valid <- function(...) here("data", "data-valid", ...)
path_stats <- function(...) here("outputs", "stats", ...)
path_figures <- function(...) here("outputs", "figures", ...)

# ---- Logistic regression -----------------------------------------------------

#' Bernoulli log-likelihood for a logistic model, written to be numerically
#' stable for large |eta|.
#'
#' @param eta Linear predictor, one value per observation.
#' @param y Binary response (0/1).
#' @return The log-likelihood, sum_i [y_i * eta_i - log(1 + exp(eta_i))].
log_likelihood <- function(eta, y) {
  sum(y * eta - pmax(eta, 0) - log1p(exp(-abs(eta))))
}

#' Bayesian variable-selection logistic regression by Metropolis-Hastings
#' within Gibbs.
#'
#' Each inclusion indicator z_j ~ Bernoulli(0.5) is updated by Gibbs sampling
#' (random scan). All coefficients, intercept included, are then updated
#' jointly with a multivariate normal random-walk proposal scaled from the
#' frequentist GLM covariance. Priors: beta_j ~ N(0, 100).
#'
#' @param X Design matrix without an intercept column.
#' @param y Binary response (0/1).
#' @param S Number of MCMC iterations.
#' @param k Proposal scaling factor for the MH step.
#' @param seed Random seed.
#' @param verbose Print progress every 100 iterations.
#' @return A list with `beta` (S x (p + 1)) and `z` (S x p) samples and the
#'   MH `acceptance_rate`.
run_bvs_logit <- function(X, y, S = 50000, k = 0.03, seed = 1, verbose = TRUE) {
  set.seed(seed)
  X <- as.matrix(X)
  p <- ncol(X)

  # Starting values and proposal covariance from the frequentist fit
  fit <- glm(y ~ X, family = binomial())
  beta <- as.numeric(coef(fit))
  Sigma <- vcov(fit)
  z <- rep(1, p)

  beta_samples <- matrix(0, S, p + 1)
  z_samples <- matrix(0, S, p)
  colnames(beta_samples) <- c("Intercept", colnames(X))
  colnames(z_samples) <- colnames(X)

  accepted <- 0
  eta <- as.numeric(beta[1] + X %*% (beta[-1] * z))
  logL <- log_likelihood(eta, y)

  for (s in 1:S) {
    # Step 1: Gibbs update of each inclusion indicator, in random order
    for (j in sample.int(p)) {
      contribution <- X[, j] * beta[j + 1]
      if (z[j] == 0) {
        eta_new <- eta + contribution
        logL_new <- log_likelihood(eta_new, y)
        prob <- plogis(logL_new - logL)
      } else {
        eta_new <- eta - contribution
        logL_new <- log_likelihood(eta_new, y)
        prob <- plogis(logL - logL_new)
      }
      z_new <- rbinom(1, 1, prob)
      if (z_new != z[j]) {
        z[j] <- z_new
        eta <- eta_new
        logL <- logL_new
      }
    }

    # Step 2: joint random-walk MH update of all coefficients
    beta_new <- as.numeric(MASS::mvrnorm(1, beta, k * Sigma))
    eta_new <- as.numeric(beta_new[1] + X %*% (beta_new[-1] * z))
    logL_new <- log_likelihood(eta_new, y)
    log_r <- logL_new - logL - sum(beta_new^2 - beta^2) / 200
    if (log(runif(1)) < log_r) {
      beta <- beta_new
      eta <- eta_new
      logL <- logL_new
      accepted <- accepted + 1
    }

    beta_samples[s, ] <- beta
    z_samples[s, ] <- z
    if (verbose && s %% 100 == 0) cat("Iteration:", s, "/", S, "\n")
  }

  list(beta = beta_samples, z = z_samples, acceptance_rate = accepted / S)
}

#' Posterior summary of effective coefficients (z_j * beta_j).
#'
#' @param gamma_post Matrix of effective-coefficient draws, one column per
#'   predictor.
#' @return A data frame with posterior mean, SD, 95% credible interval and the
#'   odds ratio exp(mean).
summarise_effective <- function(gamma_post) {
  Mean <- colMeans(gamma_post)
  data.frame(
    Predictor = colnames(gamma_post),
    Mean = round(Mean, 3),
    SD = round(apply(gamma_post, 2, sd), 3),
    Lower_95 = round(apply(gamma_post, 2, quantile, 0.025), 3),
    Upper_95 = round(apply(gamma_post, 2, quantile, 0.975), 3),
    Odds_Ratio = round(exp(Mean), 3),
    row.names = NULL
  )
}

#' Min / median / max effective sample size of the beta, z and z * beta draws.
ess_summary <- function(beta_post, z_post) {
  gamma_post <- beta_post[, -1, drop = FALSE] * z_post
  varying <- apply(z_post, 2, sd) > 0
  ess_beta <- coda::effectiveSize(coda::as.mcmc(beta_post))
  ess_z <- coda::effectiveSize(coda::as.mcmc(z_post[, varying, drop = FALSE]))
  ess_gamma <- coda::effectiveSize(coda::as.mcmc(gamma_post))
  out <- data.frame(
    Diagnostic = c("Minimum ESS", "Median ESS", "Maximum ESS"),
    Beta = c(min(ess_beta), median(ess_beta), max(ess_beta)),
    Z = c(min(ess_z), median(ess_z), max(ess_z)),
    Effective_Beta = c(min(ess_gamma), median(ess_gamma), max(ess_gamma))
  )
  out[, -1] <- round(out[, -1], 2)
  out
}

# ---- Latent class analysis ---------------------------------------------------

#' Gibbs sampler for a Bayesian latent class model with binary indicators.
#'
#' Priors: pi ~ Dirichlet(1, ..., 1) and theta_jk ~ Beta(1, 1).
#'
#' @param Y Binary indicator matrix (n x J).
#' @param K Number of latent classes.
#' @param n_iter Number of Gibbs iterations.
#' @param seed Random seed.
#' @param verbose Print progress every 1000 iterations.
#' @return A list with `pi` (n_iter x K) and `theta` (n_iter x J x K) samples.
run_lca_gibbs <- function(Y, K = 4, n_iter = 50000, seed = 123, verbose = TRUE) {
  set.seed(seed)
  n <- nrow(Y)
  J <- ncol(Y)
  C <- sample(1:K, n, replace = TRUE)
  theta <- matrix(0.5, nrow = J, ncol = K)
  pi_samples <- matrix(NA, nrow = n_iter, ncol = K)
  theta_samples <- array(NA, dim = c(n_iter, J, K))

  for (s in 1:n_iter) {
    # Step 1: class proportions, via normalised gamma draws (Dirichlet)
    nk <- tabulate(C, nbins = K)
    a <- rgamma(K, shape = nk + 1)
    pi <- a / sum(a)

    # Step 2: item-response probabilities within each class
    for (k in 1:K) {
      successes <- colSums(Y[C == k, , drop = FALSE])
      theta[, k] <- rbeta(J, 1 + successes, 1 + nk[k] - successes)
    }

    # Step 3: class memberships, vectorised over individuals
    log_prob <- matrix(0, n, K)
    for (k in 1:K) {
      log_prob[, k] <- log(pi[k]) +
        Y %*% log(theta[, k]) +
        (1 - Y) %*% log(1 - theta[, k])
    }
    log_prob <- log_prob - apply(log_prob, 1, max)
    prob <- exp(log_prob)
    prob <- prob / rowSums(prob)
    u <- runif(n)
    cum_prob <- matrix(prob[, 1], n, K - 1)
    if (K > 2) {
      for (k in 2:(K - 1)) cum_prob[, k] <- cum_prob[, k - 1] + prob[, k]
    }
    C <- 1 + rowSums(u > cum_prob)

    # Step 4: save and repeat
    pi_samples[s, ] <- pi
    theta_samples[s, , ] <- theta
    if (verbose && s %% 1000 == 0) cat("Iteration:", s, "/", n_iter, "\n")
  }

  list(pi = pi_samples, theta = theta_samples)
}
