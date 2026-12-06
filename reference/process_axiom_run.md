# Process an Axiom Genotyping Run

Runs the full pipeline for one Axiom run: reads the calls, converts
genotypes to alleles, creates the TYP and COM files, and writes the
sample ID file, all with the same date and sequence number. The calls,
report, annotation and output locations can each be in a different
folder.

## Usage

``` r
process_axiom_run(
  calls_file = NULL,
  report_file = NULL,
  annotation_file = getOption("SNPutils.annotation_file"),
  output_dir = NULL,
  ids_file = "idecha.txt",
  call_rate_threshold = getOption("SNPutils.call_rate_threshold", 0.95),
  qc_threshold = getOption("SNPutils.qc_threshold", 0.98),
  keep_data = FALSE,
  run_name = basename(dirname(calls_file))
)
```

## Arguments

- calls_file:

  Character string specifying the path to the AxiomGT1.calls.txt file.
  If NULL (default), a file chooser opens in RStudio.

- report_file:

  Character string specifying the path to the AxiomGT1.report.txt file.
  If NULL (default), a file chooser opens in RStudio.

- annotation_file:

  Character string specifying the path to the Axiom annotation file
  (.annot.csv). Default is the SNPutils.annotation_file option; if that
  is not set, a file chooser opens in RStudio.

- output_dir:

  Character string specifying the output directory where the sample ID,
  TYP, COM and log files are saved. Created if it does not exist. If
  NULL (default), a folder chooser opens in RStudio.

- ids_file:

  Character string specifying the file name (not a path) of the sample
  ID file. The date and sequence number are added to it (default:
  "idecha.txt").

- call_rate_threshold:

  Numeric. Per-sample call rate threshold passed to
  [`create_com_file`](https://labeofd.github.io/SNPutils/reference/create_com_file.md).
  Default is the SNPutils.call_rate_threshold option, or 0.95.

- qc_threshold:

  Numeric. Batch QC threshold passed to
  [`create_com_file`](https://labeofd.github.io/SNPutils/reference/create_com_file.md).
  Default is the SNPutils.qc_threshold option, or 0.98 (lab standard).

- keep_data:

  Logical indicating whether to also return the genotype data,
  conversion results and TYP data (default: FALSE). These take about 1
  GB of memory for 96 samples and 70,000 markers; the files on disk hold
  the same data.

- run_name:

  Character string used as the run name in messages (default: the name
  of the folder containing calls_file).

## Value

Invisibly, a list with the following components:

- com:

  All samples with call rate and PASS/FAIL status, from
  [`create_com_file`](https://labeofd.github.io/SNPutils/reference/create_com_file.md)

- qc_pass:

  Logical, TRUE if the batch QC check passed

- files:

  Character vector with the paths of all files saved

- ids_file:

  Character string with the path to the sample ID file

- sequence_num:

  Sequence number shared by all output files

With keep_data = TRUE, also:

- genotype_data:

  Tibble read from the calls file

- results:

  Conversion results from
  [`genotype2allelev2`](https://labeofd.github.io/SNPutils/reference/genotype2allelev2.md)

- typ:

  Result from
  [`allele2typ`](https://labeofd.github.io/SNPutils/reference/allele2typ.md)

## Details

The function performs the following key operations:

- Validates the input files, thresholds and ids_file before any work

- Extracts the processing date from the report and calls files, and
  stops if the report has no date

- Works out one sequence number for the sample ID, TYP and COM files,
  and stops if they would differ (e.g. after an incomplete run)

- Reads the calls file with
  [`read_axiom_calls`](https://labeofd.github.io/SNPutils/reference/read_axiom_calls.md)
  and the annotation file

- Converts genotypes to alleles with
  [`genotype2allelev2`](https://labeofd.github.io/SNPutils/reference/genotype2allelev2.md)

- Creates the TYP file with
  [`allele2typ`](https://labeofd.github.io/SNPutils/reference/allele2typ.md)

- Creates the COM file with
  [`create_com_file`](https://labeofd.github.io/SNPutils/reference/create_com_file.md)

- Writes the sample IDs (text after the last "\_" of each sample column)
  last, so a failed run leaves no sample ID file behind

- Prints a summary: samples passing and failing, QC verdict and files
  saved

## Options

Set these once, for example in your .Rprofile, so you do not repeat
them:

- SNPutils.annotation_file: path to the annotation file

- SNPutils.call_rate_threshold: per-sample call rate threshold

- SNPutils.qc_threshold: batch QC threshold


    options(
      SNPutils.annotation_file = "~/Documents/Axiom_Genofil2/Axiom_Genofil2.na35.r1.a1.annot.csv",
      SNPutils.qc_threshold = 0.98
    )

## File Output

All files are saved in output_dir with the same DDMMYY and XX:

- Sample IDs: "idecha_DDMMYY_XX.txt"

- TYP: "IFCE_LFR9_TYPEQ60v2_DDMMYY_XX.csv" and its log

- COM: "IFCE_LFR9_COMEQv1_DDMMYY_XX.csv" and its log Where DDMMYY is the
  processing date and XX is the sequence number (01-99).

If a run stops halfway, some files may already exist with the new
sequence number. The next run then stops and lists the numbers found:
move or delete the files from the incomplete run and run again.

## See also

[`read_axiom_calls`](https://labeofd.github.io/SNPutils/reference/read_axiom_calls.md),
[`genotype2allelev2`](https://labeofd.github.io/SNPutils/reference/genotype2allelev2.md),
[`allele2typ`](https://labeofd.github.io/SNPutils/reference/allele2typ.md),
[`create_com_file`](https://labeofd.github.io/SNPutils/reference/create_com_file.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Choose the files with the mouse (RStudio)
run <- process_axiom_run()

# Or give the paths
run <- process_axiom_run(
  calls_file = "~/Documents/2026/261202_GENOFIL2_5/AxiomGT1.calls.txt",
  report_file = "~/Documents/2026/261202_GENOFIL2_5/AxiomGT1.report.txt",
  annotation_file = "~/Documents/Axiom_Genofil2/Axiom_Genofil2.na35.r1.a1.annot.csv",
  output_dir = "~/Documents/2026/TYP-COM",
  qc_threshold = 0.98
)

# Access results
run$com
run$qc_pass
run$files
} # }
```
