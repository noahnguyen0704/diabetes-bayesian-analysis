# Bayesian Analysis of Diabetes Risk Factors (CDC BRFSS 2015)

Final project for **STAT3016**. It uses two Bayesian models, both written from scratch in R, to study
which health, lifestyle and demographic factors are associated with diabetes or prediabetes among
253,680 US adults.

📄 **[Read the full report (PDF)](STAT3016-Final-Project.pdf)**

## Research questions

1. **Which factors are most strongly associated with diabetes or prediabetes?**
   Answered with Bayesian variable-selection logistic regression.
2. **Are there distinct health and lifestyle profiles in the population, and does diabetes
   prevalence differ between them?** Answered with Bayesian latent class analysis (LCA).

## Data

[CDC Diabetes Health Indicators](https://doi.org/10.24432/C53919) (UCI Machine Learning Repository),
a cleaned version of the 2015 Behavioral Risk Factor Surveillance System (BRFSS) telephone survey:
253,680 respondents and 21 predictors (BMI, blood pressure, cholesterol, smoking, physical activity,
diet, alcohol, general health, age, sex, education, income and more). The response is
`Diabetes_binary` (0 = no diabetes, 1 = diabetes or prediabetes).

## Methods

### 1. Bayesian variable-selection logistic regression

- Logistic model with a binary inclusion indicator $z_j \sim \text{Bernoulli}(0.5)$ for each of the
  47 candidate predictors, and $\beta_j \sim N(0, 100)$ priors.
- BMI enters as a centred cubic polynomial to capture a nonlinear effect.
- **Metropolis–Hastings within Gibbs** sampler, written by hand:
  - Gibbs updates of each $z_j$ (random scan) from its exact conditional inclusion probability.
  - Joint multivariate-normal random-walk MH update of all coefficients, with the proposal
    covariance scaled from the frequentist GLM fit.
- 50,000 iterations, 10,000 burn-in, thinned to 4,000 draws.
- Outputs: posterior inclusion probabilities (PIPs), effective coefficients $z_j\beta_j$,
  odds ratios with 95% credible intervals, and diagnostics (trace plots, ACF, effective sample
  size). A reduced model refits without low-PIP predictors.
- Posterior predictive checks on overall prevalence and prevalence by subgroup.

### 2. Bayesian latent class analysis

- Four latent classes over 11 binary health-condition, lifestyle and healthcare-access indicators.
- Dirichlet(1,1,1,1) prior on class proportions and Beta priors on item-response probabilities.
- **Gibbs sampler** written by hand (class assignments, proportions, item probabilities):
  50,000 iterations, 10,000 burn-in, thinned to 2,000 draws.
- Diagnostics, class profiles, and diabetes prevalence within each class.

## Key findings

- **Strongest associations:** poor self-rated general health (OR ≈ 7.3 for "poor" vs "excellent"),
  age (OR ≈ 6.9 for ages 70–74 vs 18–24), high blood pressure (OR ≈ 1.95), high cholesterol
  (OR ≈ 1.68) and BMI.
- **BMI is nonlinear:** higher BMI always raises the log-odds, but the increase flattens at high BMI.

  ![BMI effect on log-odds](figures/bmi-log-odds.png)

- **Lifestyle:** physical activity goes with slightly lower odds. Smoking and fruit intake add little
  once other factors are included (low PIPs).
- **Four population profiles** with very different diabetes prevalence:

  | Class | Share | Profile | Diabetes/prediabetes prevalence |
  |---|---|---|---|
  | 1 | 16.8% | Poor diet, few serious conditions | 11.3% |
  | 2 | 23.8% | High BP and cholesterol despite healthy habits | 23.3% |
  | 3 | 14.8% | Multiple conditions, low activity, more smoking | 34.9% |
  | 4 | 44.6% | Generally healthy and active | 5.6% |

  ![LCA health profiles](figures/lca-health-profiles.png)

- **Limitations:** the MH chain stays highly autocorrelated (low ESS) on a dataset this size, the
  number of classes was fixed at four, and the survey is cross-sectional and self-reported, so the
  results show associations, not causes.

## Repository contents

| File | What it is |
|---|---|
| `FinalProject.qmd` | Quarto source of the report: all text, maths and R code |
| `STAT3016-Final-Project.pdf` | Rendered report (143 pages including appendix diagnostics) |
| `Final_Project.Rproj` | RStudio project file |
| `figures/` | Key figures used in this README |

## Reproducing

1. Download `diabetes_binary_health_indicators_BRFSS2015.csv` from the
   [UCI repository](https://doi.org/10.24432/C53919) (also on Kaggle as
   *Diabetes Health Indicators Dataset*) and put it in the project folder. It isn't included here
   because of its size.
2. Install the R packages:

   ```r
   install.packages(c("MASS", "coda", "ggplot2", "knitr"))
   ```

3. Render with [Quarto](https://quarto.org) (needs a LaTeX install for PDF output):

   ```bash
   quarto render FinalProject.qmd
   ```

   Both samplers run 50,000 iterations over 253,680 rows, so a full render takes several hours.
   Chunk caching (`cache: true`) is on, so later renders are fast.

## Tools

R (base R samplers, `MASS`, `coda`, `ggplot2`, `knitr`), Quarto, LaTeX.
