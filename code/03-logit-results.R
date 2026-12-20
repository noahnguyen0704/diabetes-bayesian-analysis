# 03-logit-results.R
# Diagnostics, posterior summaries and posterior predictive checks for the
# variable-selection logistic regression.
#
# In:  data/data-valid/logit-design.rds
#      data/data-input/brfss2015.rds
#      outputs/stats/logit-full-samples.rds
#      outputs/stats/logit-reduced-samples.rds
# Out: outputs/stats/logit-*.csv
#      outputs/figures/logit-*.png, bmi-log-odds.png

source(here::here("code", "00-utils.R"))
library(ggplot2)

design <- readRDS(path_valid("logit-design.rds"))
y <- design$y
X <- design$X
full <- readRDS(path_stats("logit-full-samples.rds"))
reduced <- readRDS(path_stats("logit-reduced-samples.rds"))

S <- nrow(full$beta)
burnin <- 10000
keep <- seq(burnin + 1, S, by = 10) # 4,000 retained draws

save_png <- function(file, width, height, expr) {
  png(path_figures(file), width = width, height = height, units = "in", res = 150)
  on.exit(dev.off())
  expr
}

pip_plot <- function(z_post, main) {
  pip <- sort(colMeans(z_post), decreasing = TRUE)
  barplot(pip, main = main, ylab = "PIP", ylim = c(0, 1), las = 2, cex.names = 0.7)
  abline(h = 0.5, col = "red", lty = 2)
}

trace_triplet <- function(beta_post, z_post, vars) {
  for (v in vars) {
    plot(z_post[, v], type = "l", main = paste0(v, ": z"), ylim = c(0, 1))
    plot(beta_post[, v], type = "l", main = paste0(v, ": beta"))
    plot(z_post[, v] * beta_post[, v], type = "l", main = paste0(v, ": z*beta"))
  }
}

# ---- Full model: inclusion probabilities and diagnostics ---------------------

beta_full <- full$beta[keep, ]
z_full <- full$z[keep, ]

write.csv(
  data.frame(Predictor = colnames(z_full), PIP = colMeans(z_full)),
  path_stats("logit-full-pip.csv"), row.names = FALSE
)
save_png("logit-full-pip.png", 12, 4, pip_plot(z_full, "Posterior Inclusion Probabilities"))

save_png("logit-full-trace-low-pip.png", 12, 6, {
  par(mfrow = c(3, 3))
  trace_triplet(beta_full, z_full, c("Smoker", "Fruits", "NoDocbcCost"))
})
save_png("logit-full-trace-categories.png", 14, 8, {
  par(mfrow = c(6, 3), mar = c(3, 3, 2, 1))
  trace_triplet(beta_full, z_full,
                c("Age2", "Education3", "Education5", "Income2", "Income3", "Income4"))
})
save_png("logit-full-trace-key.png", 12, 6, {
  par(mfrow = c(3, 3))
  trace_triplet(beta_full, z_full, c("HighBP", "HighChol", "GenHlth2"))
})

write.csv(ess_summary(beta_full, z_full), path_stats("logit-full-ess.csv"), row.names = FALSE)

# ACF before thinning
save_png("logit-full-acf.png", 14, 10, {
  beta_all <- full$beta[(burnin + 1):S, ]
  z_all <- full$z[(burnin + 1):S, ]
  par(mfrow = c(4, 2))
  for (v in c("HighBP", "HighChol", "Smoker", "NoDocbcCost")) {
    for (series in c("beta", "z*beta")) {
      x <- if (series == "beta") beta_all[, v] else z_all[, v] * beta_all[, v]
      if (sd(x) > 0) {
        acf(x, lag.max = 100, main = paste(v, ":", series))
      } else {
        plot.new()
        title(main = paste(v, ":", series, "(constant)"))
      }
    }
  }
})

# ---- Reduced model: inclusion probabilities and diagnostics ------------------

beta_post <- reduced$beta[keep, ]
z_post <- reduced$z[keep, ]
gamma_post <- beta_post[, -1] * z_post

write.csv(
  data.frame(Predictor = colnames(z_post), PIP = colMeans(z_post)),
  path_stats("logit-reduced-pip.csv"), row.names = FALSE
)
save_png("logit-reduced-pip.png", 12, 5, pip_plot(z_post, "PIP: Reduced Model"))
save_png("logit-reduced-trace.png", 10, 4, {
  par(mfrow = c(3, 3), mar = c(3, 4, 3, 1))
  trace_triplet(beta_post, z_post, c("MentHlth", "HighBP", "HighChol"))
})
write.csv(ess_summary(beta_post, z_post), path_stats("logit-reduced-ess.csv"), row.names = FALSE)
save_png("logit-reduced-acf.png", 12, 6, {
  par(mfrow = c(3, 2), mar = c(3, 4, 3, 1))
  for (v in c("HighBP", "HighChol", "CholCheck")) {
    acf(beta_post[, v], lag.max = 100, main = paste(v, ": beta"))
    acf(gamma_post[, v], lag.max = 100, main = paste(v, ": z*beta"))
  }
})

# ---- Posterior estimates of the effective coefficients -----------------------

groups <- list(
  lifestyle = c("PhysActivity", "Veggies", "HvyAlcoholConsump"),
  healthcare = c("CholCheck", "AnyHealthcare"),
  demographic = c("Sex", paste0("Age", 2:13), paste0("Education", 2:6), paste0("Income", 2:8)),
  health = c("HighBP", "HighChol", "Stroke", "HeartDiseaseorAttack",
             paste0("GenHlth", 2:5), "PhysHlth", "DiffWalk"),
  bmi = c("BMI_c", "BMI2", "BMI3")
)
for (g in names(groups)) {
  write.csv(summarise_effective(gamma_post[, groups[[g]], drop = FALSE]),
            path_stats(paste0("logit-posterior-", g, ".csv")), row.names = FALSE)
}

density_panel <- function(vars, titles) {
  for (i in seq_along(vars)) {
    plot(density(gamma_post[, vars[i]]), main = titles[i], xlab = "Effective coefficient")
  }
}
save_png("logit-density-lifestyle.png", 10, 3, {
  par(mfrow = c(1, 3))
  density_panel(groups$lifestyle,
                c("Physical Activity", "Vegetable Consumption", "Heavy Alcohol Consumption"))
})
save_png("logit-density-healthcare.png", 7, 3, {
  par(mfrow = c(1, 2))
  density_panel(groups$healthcare, c("Cholesterol Check", "Healthcare Coverage"))
})
save_png("logit-density-health.png", 10, 5, {
  par(mfrow = c(2, 3))
  density_panel(c("HighBP", "HighChol", "Stroke", "HeartDiseaseorAttack", "PhysHlth", "DiffWalk"),
                c("High Blood Pressure", "High Cholesterol", "Stroke",
                  "Heart Disease or Attack", "Physical Health", "Difficulty Walking"))
})

# ---- BMI effect on the log-odds ----------------------------------------------

# Rebuild the standardised polynomial terms on a grid of BMI values, using the
# centring and scaling applied in 01-data-prep.R.
bmi_raw <- readRDS(path_input("brfss2015.rds"))$BMI
bmi_c_raw <- bmi_raw - mean(bmi_raw)
standardise <- function(x, ref) (x - mean(ref)) / sd(ref)

BMI <- seq(15, 45, length.out = 200)
grid_c <- BMI - mean(bmi_raw)
bmi_coef <- colMeans(gamma_post[, groups$bmi])
eta <- bmi_coef["BMI_c"] * standardise(grid_c, bmi_c_raw) +
  bmi_coef["BMI2"] * standardise(grid_c^2, bmi_c_raw^2) +
  bmi_coef["BMI3"] * standardise(grid_c^3, bmi_c_raw^3)

bmi_plot <- ggplot(data.frame(BMI, eta), aes(x = BMI, y = eta)) +
  geom_line(colour = "steelblue", linewidth = 1) +
  labs(title = "Relationship Between BMI and Diabetes or Prediabetes",
       x = "BMI", y = "Estimated effect on log-odds") +
  theme_minimal()
ggsave(path_figures("bmi-log-odds.png"), bmi_plot, width = 7, height = 3.5, dpi = 150)

# ---- Posterior predictive checks (full model) --------------------------------

set.seed(123)
ppc_vars <- c("HighBP", "HighChol", "HeartDiseaseorAttack", "Stroke", "PhysActivity", "DiffWalk")
ppc <- expand.grid(Group = 0:1, Variable = ppc_vars, stringsAsFactors = FALSE)[, 2:1]
ppc$Observed <- mapply(function(v, g) mean(y[X[, v] == g]), ppc$Variable, ppc$Group)

rep_prev <- numeric(nrow(beta_full))
rep_groups <- matrix(NA, nrow(beta_full), nrow(ppc))
for (s in seq_len(nrow(beta_full))) {
  prob <- plogis(beta_full[s, 1] + X %*% (beta_full[s, -1] * z_full[s, ]))
  y_rep <- rbinom(length(y), 1, prob)
  rep_prev[s] <- mean(y_rep)
  for (j in seq_len(nrow(ppc))) {
    rep_groups[s, j] <- mean(y_rep[X[, ppc$Variable[j]] == ppc$Group[j]])
  }
}

obs_prev <- mean(y)
cat("Posterior predictive p-value (prevalence):", mean(rep_prev >= obs_prev), "\n")

ppc$Mean_Predicted <- colMeans(rep_groups)
ppc$Lower <- apply(rep_groups, 2, quantile, 0.025)
ppc$Upper <- apply(rep_groups, 2, quantile, 0.975)
write.csv(ppc, path_stats("logit-ppc-by-group.csv"), row.names = FALSE)

save_png("logit-ppc-prevalence.png", 7, 3, {
  hist(rep_prev, breaks = 40,
       main = "Posterior Predictive Check: Diabetes Prevalence",
       xlab = "Replicated Diabetes Prevalence")
  abline(v = obs_prev, col = "red", lwd = 2)
  legend("topright", legend = "Observed prevalence", col = "red", lwd = 2, bty = "n")
})
