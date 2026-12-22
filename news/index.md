# Changelog

## inferCSN 1.2.6

CRAN release: 2026-12-21

- **feat**: Export
  [`deletion_rank_weight()`](https://mengxu98.github.io/inferCSN/reference/deletion_rank_weight.md)
  to compute the same signed ordinal weights from deletion delta-BIC as
  [`inferCSN()`](https://mengxu98.github.io/inferCSN/reference/inferCSN.md).

## inferCSN 1.2.5

- **breaking**: Focus the package on network inference. Use
  `multiCSN::meta_cells()` and `multiCSN::subsampling()` for cell
  preprocessing.
- **feat**: Add backward deletion to
  [`fit_greedy_l0_batch()`](https://mengxu98.github.io/inferCSN/reference/fit_greedy_l0_batch.md).
  Group tied deletion scores using a relative tolerance of `1e-12`
  against each group’s maximum.

## inferCSN 1.2.4

- **breaking**: Replace `fit_srm()` with
  [`fit_greedy_l0()`](https://mengxu98.github.io/inferCSN/reference/fit_greedy_l0.md)
  and
  [`fit_greedy_l0_batch()`](https://mengxu98.github.io/inferCSN/reference/fit_greedy_l0_batch.md).
  Replace the legacy regularization, cross-validation and subsampling
  arguments in
  [`inferCSN()`](https://mengxu98.github.io/inferCSN/reference/inferCSN.md)
  with `pseudotime`, `max_support_size`, `lag_fraction` and `lag_steps`.
- **feat**: Infer static and pseudotime-ordered networks from dense or
  sparse matrices, with support for multiple branches and deterministic
  parallel output.
- **feat**: Add early-precision, signed-edge, motif, path and stability
  metrics. Align multiple networks in `plot_network_heatmap()` with
  performance labels and ground-truth borders.

## inferCSN 1.2.3

- **perf**: Streamline input validation in `check_parameters()`.

## inferCSN 1.2.2

- **breaking**: Remove `network_sift()`, `weight_sift()` and the S4
  method for data frames.

## inferCSN 1.2.1

- **fix**: Resolve a warning on Windows.

## inferCSN 1.2.0

CRAN release: 2025-10-16

- **breaking**: Remove the `srm` routines.

## inferCSN 1.1.9

- **fix**: Improve package logo rendering.

## inferCSN 1.1.8

- **feat**: Add `inferCSN_logo()` and extend `log_message()`.
- **fix**: Improve CPU core detection and resolve GCC compilation
  errors.

## inferCSN 1.1.7

CRAN release: 2025-03-30

- **breaking**: Replace `sparseCovCor()` with `sparse_cov_cor()` for
  sparse covariance and correlation.

## inferCSN 1.1.6

CRAN release: 2025-03-27

- **fix**: Correct `table_to_matrix()` and speed up matrix operations.

## inferCSN 1.1.3

- **feat**: Add functions for evaluating inferred networks.

## inferCSN 1.1.2

- **compatibility**: Update function arguments across the package.

## inferCSN 1.1.1

- **breaking**: Rename `fit_sparse_regression()` to `fit_srm()`.

## inferCSN 1.1.0

- **breaking**: Make `algorithm` an internal parameter.

## inferCSN 1.0.9

- **feat**: Add matrix conversion, sparse simulation, correlation,
  coefficient plotting and weight filtering helpers.
- **breaking**: Rename `percent_samples` to `subsampling` and `%s%` to
  `%ss%`. Update the output of `sparse_regression()` and consolidate
  metrics in `calculate_metrics()`.
- **perf**: Speed up network formatting and metric preparation with C++.

## inferCSN 1.0.8

CRAN release: 2024-08-24

- **feat**: Export `log_message()` for formatted messages using `cli`.

## inferCSN 1.0.7

- **fix**: Correct `normalization(method = "softmax")`.
- **breaking**: Stop exporting `prepare_network_data()`.

## inferCSN 1.0.6

- **feat**: Add `plot_embedding()`, `plot_weight_distribution()`,
  `check_sparsity()` and parallel matrix conversion with
  `asMatrixParallel()`.
- **breaking**: Stop exporting `check_parameters()`.
- **fix**: Correct weight filtering and scatter plots.

## inferCSN 1.0.5

CRAN release: 2024-06-26

- **feat**: Add entropy-based edge filtering with `network_sift()`,
  matrix conversion with `as_matrix()` and parallel processing with
  `map_parallel()` and `parallelize_fun()`.
- **feat**: Add `r_square()`, `plot_scatter()` and static, dynamic and
  contrast network plots. Support `heatmap_size_lock` in
  `network.heatmap()`.
- **breaking**: Rename `net.format` to
  [`network_format()`](https://mengxu98.github.io/inferCSN/reference/network_format.md)
  and replace the legacy `dynamic.networks` and `contrast.networks`
  interfaces.
- **fix**: Correct parameter validation and network filtering.

## inferCSN 1.0.3

CRAN release: 2024-04-17

- **feat**: Add `weight_filter()` and extend `network.heatmap()`
  options.

## inferCSN 1.0.2

- **feat**: Add `normalization()`, `crossweight()`,
  `crossweight_params()` and the `example_meta_data` dataset.
- **compatibility**: Extend `calculate.gene.rank()` and rename the
  matrix filter to `filter_sort.matrix`.

## inferCSN 1.0.1

CRAN release: 2024-03-15

- **perf**: Add `filter.sort.matrix()` and reduce memory use on large
  datasets.
- **compatibility**: Update `k_folds` and `regulators_num` and revise
  the names of gene ranking and model fitting functions.

## inferCSN 1.0.0

CRAN release: 2024-02-09

- **feat**: Infer cell-specific regulatory networks from single-cell
  RNA-seq data using sparse regression. Visualize networks and evaluate
  inference performance.

## inferCSN 0.99.9

CRAN release: 2024-01-10

- **perf**: Speed up `table_to_matrix()`.

## inferCSN 0.99.8

CRAN release: 2023-12-04

- **perf**: Speed up C++ routines used in network inference.

## inferCSN 0.99.7

CRAN release: 2023-10-30

- **fix**: Resolve a compilation error on CentOS.

## inferCSN 0.1.1

- **feat**: Implement sparse regression with C++ support.

## inferCSN 0.1.0

- **feat**: Initial release.
