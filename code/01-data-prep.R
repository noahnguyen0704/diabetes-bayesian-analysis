# 01-data-prep.R
# Prepare input and valid data.
#
# In:  data/data-raw/diabetes_binary_health_indicators_BRFSS2015.csv
# Out: data/data-input/brfss2015.rds        raw CSV read in, types checked
#      data/data-valid/logit-design.rds     response and design matrix for the
#                                           variable-selection logistic model
#      data/data-valid/lca-indicators.rds   response and binary indicators for
#                                           the latent class analysis

source(here::here("code", "00-utils.R"))

# ---- Input: read the raw file once and check it ------------------------------

if (!file.exists(raw_csv)) {
  stop("Download the raw data first; see data/README.md.")
}

brfss <- read.csv(raw_csv)
stopifnot(
  nrow(brfss) == 253680,
  ncol(brfss) == 22,
  !anyNA(brfss),
  all(brfss$Diabetes_binary %in% c(0, 1))
)
saveRDS(brfss, path_input("brfss2015.rds"))

# ---- Valid: design matrix for the logistic regression ------------------------

y <- as.integer(brfss$Diabetes_binary)

diabetes <- brfss
# Centred cubic polynomial for BMI
diabetes$BMI_c <- diabetes$BMI - mean(diabetes$BMI)
diabetes$BMI2 <- diabetes$BMI_c^2
diabetes$BMI3 <- diabetes$BMI_c^3
# Ordinal variables as categorical (dummy-coded against the lowest level)
diabetes$GenHlth <- factor(diabetes$GenHlth)
diabetes$Age <- factor(diabetes$Age)
diabetes$Education <- factor(diabetes$Education)
diabetes$Income <- factor(diabetes$Income)
diabetes$Diabetes_binary <- NULL
diabetes$BMI <- NULL

X <- model.matrix(~ ., data = diabetes)[, -1]
X[, "BMI_c"] <- scale(X[, "BMI_c"])
X[, "BMI2"] <- scale(X[, "BMI2"])
X[, "BMI3"] <- scale(X[, "BMI3"])
stopifnot(ncol(X) == 47)

saveRDS(list(y = y, X = X), path_valid("logit-design.rds"))

# ---- Valid: binary indicators for the latent class analysis ------------------

lca_vars <- c(
  "HighBP", "HighChol", "CholCheck", "Smoker",
  "Stroke", "HeartDiseaseorAttack", "PhysActivity",
  "Fruits", "Veggies", "HvyAlcoholConsump", "DiffWalk"
)
Y <- as.matrix(brfss[, lca_vars])
stopifnot(all(Y %in% c(0, 1)))

saveRDS(list(y = y, Y = Y), path_valid("lca-indicators.rds"))
