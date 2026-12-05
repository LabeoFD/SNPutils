# Rename a File with the Report Date and a Sequence Number

Renames a .txt or .csv file to name_DDMMYY_XX.ext, where DDMMYY is the
processing date read from an Axiom GT report and XX is the next free
sequence number (01 to 99).

## Usage

``` r
rename_with_date_seq(report_path, file_path)
```

## Arguments

- report_path:

  Character string specifying the path to the AxiomGT1.report.txt file
  from which the processing date will be extracted. This file must
  contain the Affymetrix timestamp header line.

- file_path:

  Character string specifying the path to the .txt or .csv file to
  rename.

## Value

Invisibly, a character string with the new file path, or file_path
unchanged if the file was not renamed.

## Details

The function performs the following key operations:

- Validates that both files exist and that the file is .txt or .csv

- Extracts the processing date from the report header (DDMMYY format)

- Finds the highest sequence number already used for the same name, date
  and extension in the folder, and uses the next one

- Renames the file, or copies it and removes the original if renaming
  fails (e.g. across disks or network shares)

The file is left unchanged when:

- no date is found in the report, or the date cannot be parsed

- the file name already ends with \_DDMMYY_XX

## File Output

Files are renamed with the naming convention:

- "name_DDMMYY_XX.ext" Where DDMMYY is the processing date and XX is the
  sequence number (01-99). Only files with exactly two digits are
  counted, and the extension case is ignored. An error is raised when
  sequence 99 is already used.

## See also

[`create_com_file`](https://labeofd.github.io/SNPutils/reference/create_com_file.md)
which uses the same date and sequence naming

## Examples

``` r
if (FALSE) { # \dontrun{
# Write sample IDs and rename the file with the report date
readr::write_lines(c("S.2026.53448-6.CEL", "S.2026.62841-1.CEL"), "idecha.txt")
rename_with_date_seq("path/to/AxiomGT1.report.txt", "idecha.txt")
# Renamed: idecha.txt -> idecha_261126_01.txt

# A second run on the same date gets the next sequence number
readr::write_lines(c("S.2026.53448-6.CEL", "S.2026.62841-1.CEL"), "idecha.txt")
rename_with_date_seq("path/to/AxiomGT1.report.txt", "idecha.txt")
# Renamed: idecha.txt -> idecha_261126_02.txt
} # }
```
