# ThreshGen

An R package with genomic prediction models for traits in which many records are zero, and the code of the study that compares them in simulated and chicken data.

| Model | Function | Treatment of zeros |
|---|---|---|
| A, linear | `fast_linear()` | log(y + c), or zeros at the smallest positive record, or zeros as missing |
| B, threshold | `fast_threshold()` | lowest of four ordered classes |
| C, hurdle | `fast_hurdle()` | separate occurrence (logit or probit) and log-normal intensity |
| D, Tobit | `fast_tobit()` | records below a detection limit |

All are Bayesian animal models, fitted by Gibbs sampling in the eigenvectors of the genomic relationship matrix. `fit_all()` fits every model to one training set and predicts the validation individuals. `simulate_records()` and `add_zeros()` create zeros under three mechanisms.

## Install

A C++ compiler is needed (Xcode command line tools on macOS, Rtools on Windows).

```r
install.packages("remotes")
remotes::install_github("momenmehdi/ThreshGen")
```

## Example

```r
library(ThreshGen)
example(fit_all)
```

The example uses 300 iterations so that it runs in seconds. For real use, keep the default of 12,000 and check convergence with `chain_summary()`.

## Repository

| Path | Content |
|---|---|
| `R/`, `src/`, `man/` | the package |
| `analysis/` | scripts, settings and Slurm jobs of the study; see [analysis/README.md](analysis/README.md) |
| `development/` | exploratory checks that are not part of the study; see [development/README.md](development/README.md) |

## Licence

GPL-3, see [LICENSE.md](LICENSE.md).
