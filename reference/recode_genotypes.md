# Recode Numeric Genotype Data to Character Labels

This function converts numeric genotype codes to their corresponding
character labels: -1 -\> "NoCall", 0 -\> "AA", 1 -\> "AB", 2 -\> "BB"

## Usage

``` r
recode_genotypes(genotype_data, id_column = "probeset_id")
```

## Arguments

- genotype_data:

  A data frame containing genotype data with a probeset_id column and
  numeric genotype columns coded as -1, 0, 1, or 2

- id_column:

  Character string specifying the name of the ID column to exclude from
  recoding (default: "probeset_id")

## Value

A data frame with the same structure as input, but with numeric genotype
values recoded to character labels

## Examples

``` r
# Create sample data
sample_data <- data.frame(
  probeset_id = c("SNP1", "SNP2", "SNP3"),
  sample1 = c(-1, 0, 1),
  sample2 = c(0, 1, 2),
  sample3 = c(2, -1, 0)
)

# Recode genotypes
recoded_data <- recode_genotypes(sample_data)
print(recoded_data)
#>   probeset_id sample1 sample2 sample3
#> 1        SNP1  NoCall      AA      BB
#> 2        SNP2      AA      AB  NoCall
#> 3        SNP3      AB      BB      AA
```
