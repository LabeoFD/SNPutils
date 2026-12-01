# Validate Allele Assignments

Validates allele assignments according to standard rules for genetic
data.

## Usage

``` r
validateAlleles(allele_lookup, verbose = TRUE)
```

## Arguments

- allele_lookup:

  A data frame with probeset_id, allele_a, and allele_b columns

- verbose:

  Logical indicating whether to print validation results

## Value

A list containing validation information and rule violations
