# Convert Allele Data to TYP Format

This function converts allele genotype data from conversion results into
TYP format, suitable for genetic analysis workflows. It processes SNP
genotype data, extracts processing information from Axiom calls files,
and creates formatted output with proper headers and metadata.

## Usage

``` r
allele2typ(
  conversion_results,
  calls_file_path,
  output_dir = NULL,
  save_file = FALSE,
  save_log = FALSE
)
```

## Arguments

- conversion_results:

  A list containing conversion results with a 'results' component. The
  'results' component must be a data frame with columns: Sample_ID,
  probeset_id, and allele_genotype. Sample_ID can contain .CEL
  extensions which will be removed.

- calls_file_path:

  Character string specifying the path to the AxiomGT1.calls.txt file
  from which processing date information will be extracted. This file
  must contain the Affymetrix timestamp header line.

- output_dir:

  Character string specifying the output directory path where files will
  be saved. Can be absolute or relative path. Required when save_file or
  save_log is TRUE. Default is NULL.

- save_file:

  Logical indicating whether to save the formatted output as a CSV file.
  When TRUE, creates a file named "IFCE_LFR9_TYPEQ60v2_DDMMYY_XX.csv"
  where DDMMYY is the processing date and XX is a sequence number.
  Default is FALSE.

- save_log:

  Logical indicating whether to save detailed processing logs as a text
  file. Creates a corresponding log file with "\_log.txt" suffix.
  Default is FALSE.

## Value

A list with the following components:

- data:

  Processed tibble with columns: Sample Name (without .CEL), SNP Name,
  Allele1-Fwd, Allele2-Fwd, sorted by Sample Name and SNP Name. Ready
  for further R processing.

- formatted:

  Single-column tibble (V1) containing the complete formatted output
  with header section and data, suitable for file writing.

- header_info:

  Tibble containing metadata information with Parameter and Value
  columns including GSGT Version, Processing Date, Content, and
  sample/SNP counts.

- file_path:

  Character string with full path to the saved CSV file, or NULL if
  save_file was FALSE or saving failed.

- log_content:

  Character vector containing detailed processing log messages for
  debugging and verification purposes.

## Details

The function performs the following key operations:

- Validates input data structure and required columns

- Removes .CEL extensions from Sample_ID values

- Splits allele_genotype into separate Allele1-Fwd and Allele2-Fwd
  columns

- Renames columns to GSGT format (Sample Name, SNP Name, Allele1-Fwd,
  Allele2-Fwd) and sorts by Sample Name and SNP Name

- Extracts processing date from Axiom calls file header

- Creates formatted header with metadata (GSGT version, processing date,
  counts)

- Generates properly formatted CSV output with header section and data
  section

- Implements file versioning (sequence numbers) to prevent overwrites

- Provides comprehensive error handling and logging

The output CSV file structure includes:

- header section with metadata as Parameter,Value pairs

- data section with SNP genotype data in proper CSV columns

- Automatic file versioning with sequence numbers (01, 02, 03)

## Input Requirements

The conversion_results\$results data frame must contain:

- Sample_ID: Sample identifiers (can include .CEL extension)

- probeset_id: SNP probe set identifiers

- allele_genotype: Genotype calls in format "A/T", "G/C", etc.

The calls_file_path must point to an Axiom calls file containing:

- Header line with "#%affymetrix-algorithm-param-apt-time-str" for date
  extraction

## File Output

When save_file = TRUE, creates files with naming convention:

- CSV: "IFCE_LFR9_TYPEQ60v2_DDMMYY_XX.csv"

- Log: "IFCE_LFR9_TYPEQ60v2_DDMMYY_XX_log.txt" Where DDMMYY is
  processing date and XX is sequence number (01-03).

## See also

[`write_csv`](https://readr.tidyverse.org/reference/write_delim.html)
for CSV writing functionality
[`parse_date_time`](https://lubridate.tidyverse.org/reference/parse_date_time.html)
for date parsing

## Examples

``` r
if (FALSE) { # \dontrun{
# Basic usage - process data without saving
result <- allele2typ(
  conversion_results = my_conversion_data,
  calls_file_path = "path/to/AxiomGT1.calls.txt"
)

# Access processed data
processed_data <- result$data
header_info <- result$header_info

# Save files to output directory
result <- allele2typ(
  conversion_results = my_conversion_data,
  calls_file_path = "path/to/AxiomGT1.calls.txt",
  output_dir = "output/genotypes",
  save_file = TRUE,
  save_log = TRUE
)

# Check file path and log
cat("File saved to:", result$file_path)
cat("Processing log:\n", paste(result$log_content, collapse = "\n"))
} # }
```
