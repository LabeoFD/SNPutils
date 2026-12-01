# Validate TYP and COM Data Consistency

This function validates that TYP (genotype) and COM (phenotype) datasets
have consistent sample IDs and that the TYP data contains the expected
number of SNPs. It performs comprehensive checks and provides detailed
reporting of any mismatches.

## Usage

``` r
validate_typcom(
  typ_data,
  com_data,
  expected_snp_count = 60752,
  show_mismatched_samples = TRUE,
  max_show = 10,
  verbose = FALSE,
  save_log = FALSE,
  log_file = "typcom_validation_log.txt",
  output_dir = NULL
)
```

## Arguments

- typ_data:

  A list containing TYP data with a `data` component that includes
  `Sample_ID` and `SNP_Name` columns.

- com_data:

  A data frame containing COM data with a `Sample ID` column.

- expected_snp_count:

  Integer. The expected number of unique SNPs in the TYP data. Default
  is 60752.

- show_mismatched_samples:

  Logical. Whether to display samples that don't match between datasets.
  Default is TRUE.

- max_show:

  Integer. Maximum number of mismatched samples to display. Default is
  10.

- verbose:

  Logical. Whether to print detailed validation results to console.
  Default is FALSE.

- save_log:

  Logical. Whether to save validation results to a log file. Default is
  FALSE.

- log_file:

  Character. Name of the log file when `save_log = TRUE`. Default is
  "typcom_validation_log.txt".

- output_dir:

  Character. Directory path where the log file should be saved. Required
  when `save_log = TRUE`. Default is NULL.

## Value

Invisibly returns a logical value: TRUE if validation passes, FALSE if
validation fails.

## Details

The function performs the following validations:

- Sample count consistency between TYP and COM datasets

- Complete overlap of sample IDs between datasets

- Correct number of SNPs in TYP data

When validation fails, the function provides detailed information about:

- Sample count differences

- Samples present in one dataset but not the other

- SNP count discrepancies

## Examples

``` r
if (FALSE) { # \dontrun{
# Basic validation
result <- validate_typcom(typ_data, com_data)

# Verbose output with custom SNP count
validate_typcom(typ_data, com_data,
                expected_snp_count = 50000,
                verbose = TRUE)

# Save validation log
validate_typcom(typ_data, com_data,
                save_log = TRUE,
                output_dir = "~/validation_logs")
} # }
```
