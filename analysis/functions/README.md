# Explanation of code


## Jackstraw LFA analysis

These are the only scripts called externally, by scripts in `../{HO,TGP,HGDP}/scripts/*.R`

- `jackstrawQC.R`: Hacky way to make sure missing and negative stats are ignored (that is, do not have non-missing p-values)
- `pi0est_mod.R`: A robust way to estimate pi0 (the latest `qvalue` package version can die in some cases, this code prevents that and returns meaningful estimates for those cases)
- `snpQC.R`: for applying missingness and MAF filters in R code

