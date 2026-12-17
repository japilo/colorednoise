# colorednoise 1.1.3

## colorednoise 1.1.3
* `unstructured_pop` and the noise vignette now use `map` instead of `rerun`, which is about to be deprecated in `purrr`
* `matrix_model` can now better handle input data with repeat rows and all zero rows (better indexing)
* Unit tests have been added to improve test coverage of the simulation functions
* There is now an informative error message if the user attempts to run `matrix_model` with zero variance in a vital rate

## colorednoise 1.1.2
* Debugged some issues with sparse matrices in `matrix_model`.

## colorednoise 1.1.1
* Patched the issue with `@docType package` in `roxygen2`.

## colorednoise 1.1.0

* New function exported: `stdev_transform`, which adapts standard deviations to different probability distributions.
* colorednoise now runs on `data.table` instead of `dplyr`, `tibble`, and `tidyr` for faster simulations.

## colorednoise 1.0.5

* Updated to be compatible with `tidyr` v1.0.0

## colorednoise 1.0.4

* Updated to be compatible with `tibble` v2.0.0

## colorednoise 1.0.3

* `matrix_model` now has more options for dealing with survival values erroneously set to >1.

## colorednoise 1.0.2

* The Makevars have been tweaked so the package runs on more operating systems and compilers.
* `colorednoise` no longer depends on the deprecated package `purrrlyr`.

## colorednoise 1.0.0

* `colorednoise` can now execute matrix population models with the `matrix_model` function, along with its helper functions `colored_multi_rnorm`, `multi_rnorm`, and `cor2cov`.
* Renamed `raw_noise` to `colored_noise` and `timeseries` to `unstructured_pop`.
* The package now has a more extensive testing suite.

## colorednoise 0.0.2

* Recoded the `raw_noise` and `timeseries` functions in Rcpp.
* Changed `timeseries` to take separate autocorrelation values for survival and fertility.
* The output variance of survival probabilities in `timeseries` now reliably matches the input variance.
