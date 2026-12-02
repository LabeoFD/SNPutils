# Create COM File from Axiom GT Report

Reads and processes an Axiom GT report file, extracting date information
and sample call rate data with quality comments and pass/fail status.

## Usage

``` r
create_com_file(
  file_path,
  call_rate_threshold = 0.95,
  save_file = TRUE,
  output_dir = "Documents/TYP-COM",
  save_log = TRUE,
  qc_threshold = 0.985
)
```

## Arguments

- file_path:

  Character string. Path to the AxiomGT report file (.txt)

- call_rate_threshold:

  Numeric. Per-sample call rate threshold: samples at or above it PASS
  and are written to the COM file (default: 0.95)

- save_file:

  Logical. Whether to save the COM file with PASS samples only (default:
  TRUE)

- output_dir:

  Character string. Output directory (default: "Documents/TYPE")

- save_log:

  Logical. Whether to save processing log file (default: TRUE)

- qc_threshold:

  Numeric. Batch QC threshold: the mean call rate of the passing samples
  must be at or above it for the batch QC check to PASS (default: 0.985)

## Value

A tibble containing all processed sample data

## Examples

``` r
if (FALSE) { # \dontrun{
result <- create_com_file("path/to/AxiomGT1.report.txt")
result <- create_com_file("file.txt", call_rate_threshold = 0.98, save_file = FALSE)
result <- create_com_file("file.txt", qc_threshold = 0.99)
} # }
```
