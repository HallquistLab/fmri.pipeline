# Estimate population model frequencies from participant log evidences

Variational random-effects Bayesian model selection with a uniform
Dirichlet prior and equal prior odds on equal versus varying population
frequencies.

## Usage

``` r
l1_model_bms(log_evidence)

# S3 method for class 'l1_model_bms'
print(x, digits = 4L, ...)
```

## Arguments

- log_evidence:

  Finite numeric matrix with independent participants in rows and at
  least two named candidate models in columns. Log Bayes factors against
  a common reference are equivalent. Supply one spatial outcome at a
  time.

- x:

  An `l1_model_bms` object returned by `l1_model_bms()`.

- digits:

  Number of decimal digits for formatted numeric output.

- ...:

  Unused; included for S3 generic compatibility.

## Value

An object of class `"l1_model_bms"` (a list) with model frequencies,
marginal 95 exceedance probabilities (`$models`), Bayesian omnibus risk
(`$bor`), the input `$log_evidence`, and the participant-by-model
assignment probabilities (`$assignment`).

## References

Stephan et al. (2009), doi:10.1016/j.neuroimage.2009.03.025. Rigoux et
al. (2014), doi:10.1016/j.neuroimage.2013.08.065.
