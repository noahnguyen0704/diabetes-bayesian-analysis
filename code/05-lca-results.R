# 05-lca-results.R
# Diagnostics, class profiles and diabetes prevalence by latent class.
#
# In:  data/data-valid/lca-indicators.rds
#      outputs/stats/lca-samples.rds
# Out: outputs/stats/lca-*.csv
#      outputs/figures/lca-*.png

source(here::here("code", "00-utils.R"))
library(ggplot2)
library(coda)

lca_data <- readRDS(path_valid("lca-indicators.rds"))
y <- lca_data$y
Y <- lca_data$Y
vars <- colnames(Y)
lca <- readRDS(path_stats("lca-samples.rds"))

K <- ncol(lca$pi)
n_iter <- nrow(lca$pi)
burn_in <- 10000
thin <- 20
keep <- seq(burn_in + thin, n_iter, by = thin) # 2,000 retained draws

pi_post <- lca$pi[keep, ]
theta_post <- lca$theta[keep, , , drop = FALSE]

save_png <- function(file, width, height, expr) {
  png(path_figures(file), width = width, height = height, units = "in", res = 150)
  on.exit(dev.off())
  expr
}

# ---- Diagnostics -------------------------------------------------------------

save_png("lca-trace-proportions.png", 8, 5, {
  par(mfrow = c(2, 2))
  for (k in 1:K) {
    plot(pi_post[, k], type = "l", main = paste("Class", k),
         xlab = "Retained sample", ylab = "Class proportion")
  }
})
save_png("lca-trace-proportions-combined.png", 8, 3, {
  matplot(pi_post, type = "l", lty = 1, col = 1:K,
          xlab = "Retained sample", ylab = "Class proportion",
          main = "Trace Plots of Latent Class Proportions")
  legend("topright", legend = paste("Class", 1:K), col = 1:K, lty = 1, bty = "n")
})
save_png("lca-trace-highbp.png", 8, 5, {
  par(mfrow = c(2, 2))
  for (k in 1:K) {
    plot(theta_post[, 1, k], type = "l", main = paste("HighBP - Class", k),
         xlab = "Retained sample", ylab = "Probability")
  }
})

write.csv(
  data.frame(Class = paste("Class", 1:K), ESS = round(effectiveSize(mcmc(pi_post)), 2)),
  path_stats("lca-ess-proportions.csv"), row.names = FALSE
)
ess_theta <- apply(theta_post, c(2, 3), function(x) effectiveSize(mcmc(x)))
dimnames(ess_theta) <- list(vars, paste("Class", 1:K))
write.csv(round(ess_theta, 2), path_stats("lca-ess-probabilities.csv"))

save_png("lca-acf-proportions.png", 8, 5, {
  par(mfrow = c(2, 2))
  for (k in 1:K) acf(pi_post[, k], main = paste("Class", k), lag.max = 30)
})
save_png("lca-acf-highbp.png", 8, 5, {
  par(mfrow = c(2, 2))
  for (k in 1:K) acf(theta_post[, 1, k], main = paste("HighBP - Class", k), lag.max = 30)
})

# ---- Posterior estimates -----------------------------------------------------

pi_mean <- colMeans(pi_post)
pi_ci <- apply(pi_post, 2, quantile, c(0.025, 0.975))
write.csv(
  data.frame(Class = paste("Class", 1:K), Mean = pi_mean,
             Lower = pi_ci[1, ], Upper = pi_ci[2, ]),
  path_stats("lca-class-proportions.csv"), row.names = FALSE
)

theta_mean <- apply(theta_post, c(2, 3), mean)
dimnames(theta_mean) <- list(vars, paste("Class", 1:K))
write.csv(round(theta_mean, 3), path_stats("lca-item-probabilities.csv"))

# ---- Class profiles ----------------------------------------------------------

profile_df <- expand.grid(
  Variable = vars,
  Class = paste0("Class ", 1:K, " (", round(pi_mean, 3), ")")
)
profile_df$Probability <- as.vector(theta_mean)

profile_plot <- function(indicators, title) {
  df <- subset(profile_df, Variable %in% indicators)
  df$Variable <- factor(df$Variable, levels = indicators)
  ggplot(df, aes(x = Variable, y = Probability, colour = Class, group = Class)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = title, x = "Indicator", y = "Probability", colour = "Latent class") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

bad_vars <- c("HighBP", "HighChol", "Smoker", "Stroke",
              "HeartDiseaseorAttack", "HvyAlcoholConsump", "DiffWalk")
good_vars <- c("CholCheck", "PhysActivity", "Fruits", "Veggies")

ggsave(path_figures("lca-health-profiles.png"),
       profile_plot(bad_vars, "Health Conditions and Risk Factors Across Latent Classes"),
       width = 8, height = 5, dpi = 150)
ggsave(path_figures("lca-lifestyle-profiles.png"),
       profile_plot(good_vars, "Healthy Behaviours and Healthcare Access Across Latent Classes"),
       width = 8, height = 5, dpi = 150)

# ---- Diabetes prevalence by most likely class --------------------------------

log_prob <- sapply(1:K, function(k) {
  log(pi_mean[k]) + Y %*% log(theta_mean[, k]) + (1 - Y) %*% log(1 - theta_mean[, k])
})
assigned_class <- max.col(log_prob)
prevalence <- aggregate(y, by = list(Class = assigned_class), FUN = mean)
names(prevalence)[2] <- "Diabetes_Prevalence"
write.csv(prevalence, path_stats("lca-diabetes-prevalence.csv"), row.names = FALSE)
