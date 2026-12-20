# 02-logit-mcmc.R
# Fit the Bayesian variable-selection logistic regression (MH within Gibbs).
#
# 1. Full model with all 47 predictors.
# 2. Reduced model without the three low-PIP predictors (Smoker, Fruits,
#    NoDocbcCost).
#
# Each run: 50,000 iterations, proposal scale k = 0.03. Expect several hours.
#
# In:  data/data-valid/logit-design.rds
# Out: outputs/stats/logit-full-samples.rds
#      outputs/stats/logit-reduced-samples.rds

source(here::here("code", "00-utils.R"))

design <- readRDS(path_valid("logit-design.rds"))
y <- design$y
X <- design$X

# ---- Full model --------------------------------------------------------------

full <- run_bvs_logit(X, y, S = 50000, k = 0.03, seed = 1)
cat("Full model MH acceptance rate:", full$acceptance_rate, "\n")
saveRDS(full, path_stats("logit-full-samples.rds"))

# ---- Reduced model -----------------------------------------------------------

dropped <- c("Smoker", "Fruits", "NoDocbcCost")
X_reduced <- X[, !colnames(X) %in% dropped, drop = FALSE]

reduced <- run_bvs_logit(X_reduced, y, S = 50000, k = 0.03, seed = 1)
cat("Reduced model MH acceptance rate:", reduced$acceptance_rate, "\n")
saveRDS(reduced, path_stats("logit-reduced-samples.rds"))
