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
  save_log = TRUE
)
```

## Arguments

- file_path:

  Character string. Path to the AxiomGT report file (.txt)

- call_rate_threshold:

  Numeric. Threshold for call rate quality (default: 0.95)

- save_file:

  Logical. Whether to save the COM file with PASS samples only (default:
  TRUE)

- output_dir:

  Character string. Output directory (default: "Documents/TYPE")

- save_log:

  Logical. Whether to save processing log file (default: TRUE)

## Value

A tibble containing all processed sample data

## Examples

``` r
if (FALSE) { # \dontrun{
result <- create_com_file("path/to/AxiomGT1.report.txt")
result <- create_com_file("file.txt", call_rate_threshold = 0.98, save_file = FALSE)
} # }
```
