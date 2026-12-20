**Data source** CDC Diabetes Health Indicators, UCI Machine Learning Repository

**Data link** <https://doi.org/10.24432/C53919> (also on Kaggle as *Diabetes Health Indicators Dataset*)

**Data received** 2026-11-01

The data is a cleaned version of the CDC's 2015 Behavioral Risk Factor Surveillance System (BRFSS)
telephone survey: 253,680 respondents and 22 variables. It is public under a CC BY 4.0 licence, but
the files are not committed here because of their size. Download
`diabetes_binary_health_indicators_BRFSS2015.csv` and save it in `data-raw/`.

| Folder | Contents | Created by |
|---|---|---|
| `data-raw/` | The CSV exactly as downloaded. Read-only: never edit it. | You (download) |
| `data-input/` | `brfss2015.rds`: the raw CSV read into R and checked (size, no missing values, 0/1 response). | `code/01-data-prep.R` |
| `data-valid/` | `logit-design.rds`: response and 47-column design matrix (centred, scaled BMI polynomial and dummy-coded ordinal variables). `lca-indicators.rds`: response and the 11 binary LCA indicators. | `code/01-data-prep.R` |
