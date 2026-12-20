# 04-lca-gibbs.R
# Fit the four-class Bayesian latent class model by Gibbs sampling.
#
# 50,000 iterations over 253,680 people. Expect several hours.
#
# In:  data/data-valid/lca-indicators.rds
# Out: outputs/stats/lca-samples.rds

source(here::here("code", "00-utils.R"))

lca_data <- readRDS(path_valid("lca-indicators.rds"))

lca <- run_lca_gibbs(lca_data$Y, K = 4, n_iter = 50000, seed = 123)
saveRDS(lca, path_stats("lca-samples.rds"))
