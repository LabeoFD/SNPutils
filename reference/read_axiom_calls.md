# Read an Axiom Calls File

Reads an AxiomGT1.calls.txt file, skipping the Affymetrix header lines
starting with "#", and returns the genotype table.

## Usage

``` r
read_axiom_calls(calls_file)
```

## Arguments

- calls_file:

  Character string specifying the path to the AxiomGT1.calls.txt file.

## Value

A tibble with a probeset_id column and one column per sample (CEL file),
with genotype codes (0, 1, 2, -1).

## Details

The function performs the following key operations:

- Validates that the file exists

- Counts the header lines starting with "#", however many there are

- Reads the tab-delimited table that follows the header

- Removes stray spaces from column names

## See also

[`process_axiom_run`](https://labeofd.github.io/SNPutils/reference/process_axiom_run.md)
to run the full pipeline from a run folder

## Examples

``` r
if (FALSE) { # \dontrun{
genotype_data <- read_axiom_calls("path/to/AxiomGT1.calls.txt")

# Number of samples and markers
sum(grepl("\\.CEL$", names(genotype_data)))
nrow(genotype_data)
} # }
```
