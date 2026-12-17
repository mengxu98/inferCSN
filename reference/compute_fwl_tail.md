# Compute post-fit FWL conditional ranking tail

Compute post-fit FWL conditional ranking tail

## Usage

``` r
compute_fwl_tail(
  gram,
  xty,
  response_ss,
  supports,
  candidates,
  n_obs,
  cores = 1L
)
```

## Arguments

- gram:

  Numeric square predictor cross-product matrix.

- xty:

  Numeric predictor-by-response cross-product matrix.

- response_ss:

  Numeric response sums of squares.

- supports:

  List of one-based selected support indices per response.

- candidates:

  List of one-based eligible candidate indices per response.

- n_obs:

  Number of observations used for scoring.

- cores:

  Number of OpenMP threads.

## Value

A list with \`predictor_index\`, \`target_index\`, \`score\`, \`sign\`,
and \`singular_fallbacks\`.
