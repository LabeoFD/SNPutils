# introduction-to-SNPutils

## Introduction to SNPutils

## Overview

SNPutils is an R package designed to convert numerical genotype data (0,
1, 2) to allele pairs. The package provides tools for:

- Converting genotype codes to actual allele pairs
- Converting numeric genotype codes to character labels
- Validating allele assignments according to standard genetic rules
- Generating standardized output formats (TYP and COM)
- Handling indels (insertions/deletions) correctly
- Performing quality control checks on genotype data

## Installation

You can install SNPutils from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("LabeoFD/SNPutils")
```

## Basic Concepts

In genetic data processing, genotypes are often represented as numerical
codes:

- -1: Failed genotype call (NoCall)
- 0: Homozygous for the first allele (A/A)
- 1: Heterozygous (A/B)
- 2: Homozygous for the second allele (B/B)

These codes are convenient for computation. SNPutils converts these
codes to either:

1.  Biologically meaningful allele pairs using annotation data
2.  Human-readable character labels for quality control and reporting

## Example Data

SNPutils comes with example datasets to demonstrate its functionality:

``` r

library(SNPutils)

# Load the example data
data(example_genotypes)
data(example_annotations)

# Examine the genotype data
head(example_genotypes)
#>   probeset_id Sample1 Sample2 Sample3
#> 1        SNP1       0       2       2
#> 2        SNP2       0       1       1
#> 3        SNP3       1       1       0
#> 4        SNP4       1       0       2
#> 5        SNP5       2       0       0
#> 6        SNP6       1       1       2
```

The genotype data contains:

- A `probeset_id` column with SNP identifiers
- Columns for each sample (Sample1, Sample2, Sample3) with genotype
  codes (0, 1, 2)

## Examine the annotation data

``` r

head(example_annotations)
#>   Probe.Set.ID Chromosome Physical.Position Allele.A Allele.B
#> 1         SNP1          9          35958693        T        G
#> 2         SNP2         11          61564642        A        C
#> 3         SNP3         19          99793111        A        C
#> 4         SNP4         14          22319761        T        G
#> 5         SNP5         16          41066538        A        G
#> 6         SNP6         13          20182616        T        C
```

The annotation data contains:

- A `Probe.Set.ID` column matching the probeset_id values
- Chromosome and position information
- `Allele.A` and `Allele.B` columns specifying the nucleotides

The example data contains both standard SNPs and indels. For indels, the
`Allele.A` column contains a deletion marker (“-”) and `Allele.B`
contains the insertion sequence.

## Core Functionality

## Recoding genotype data

The
[`recode_genotypes()`](https://labeofd.github.io/SNPutils/reference/recode_genotypes.md)
function converts numeric call codes to their corresponding genotype
call codes, making the data more readable and interpretable.

## Genotype Coding System

The function uses the standard genotype coding:

- -1 → “NoCall” (missing genotype call)
- 0 → “AA” (homozygous for allele A)
- 1 → “AB” (heterozygous)
- 2 → “BB” (homozygous for allele B)

``` r

# Convert numeric codes to genotype
recoded_data <- recode_genotypes(example_genotypes)

print("Recoded genotype data:")
#> [1] "Recoded genotype data:"
head(recoded_data)
#>   probeset_id Sample1 Sample2 Sample3
#> 1        SNP1      AA      BB      BB
#> 2        SNP2      AA      AB      AB
#> 3        SNP3      AB      AB      AA
#> 4        SNP4      AB      AA      BB
#> 5        SNP5      BB      AA      AA
#> 6        SNP6      AB      AB      BB
```

## Converting Genotypes to Alleles

The main function
[`genotype2allele()`](https://labeofd.github.io/SNPutils/reference/genotype2allele.md)
converts numeric genotype codes to allele pairs:

``` r

# Convert genotypes to alleles
results <- genotype2allele(example_genotypes, example_annotations)
#> No rule violations found - all rules are respected.

# View the structure of the results
str(results)
#> List of 2
#>  $ validation:List of 2
#>   ..$ allele_validation: tibble [20 × 12] (S3: tbl_df/tbl/data.frame)
#>   .. ..$ probeset_id : chr [1:20] "SNP1" "SNP10" "SNP11" "SNP12" ...
#>   .. ..$ allele_a    : chr [1:20] "T" "T" "-" "-" ...
#>   .. ..$ allele_b    : chr [1:20] "G" "C" "A" "G" ...
#>   .. ..$ is_indel    : logi [1:20] FALSE FALSE TRUE TRUE TRUE TRUE ...
#>   .. ..$ is_multibase: logi [1:20] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>   .. ..$ is_AT_SNP   : logi [1:20] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>   .. ..$ is_CG_SNP   : logi [1:20] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>   .. ..$ is_other_SNP: logi [1:20] TRUE TRUE FALSE FALSE FALSE FALSE ...
#>   .. ..$ rule2_check : logi [1:20] TRUE TRUE TRUE TRUE TRUE TRUE ...
#>   .. ..$ rule3_check : logi [1:20] TRUE TRUE TRUE TRUE TRUE TRUE ...
#>   .. ..$ rule4_check : logi [1:20] TRUE TRUE TRUE TRUE TRUE TRUE ...
#>   .. ..$ rule5_check : logi [1:20] TRUE TRUE TRUE TRUE TRUE TRUE ...
#>   ..$ rule_violations  : tibble [0 × 13] (S3: tbl_df/tbl/data.frame)
#>   .. ..$ probeset_id : chr(0) 
#>   .. ..$ allele_a    : chr(0) 
#>   .. ..$ allele_b    : chr(0) 
#>   .. ..$ is_indel    : logi(0) 
#>   .. ..$ is_multibase: logi(0) 
#>   .. ..$ is_AT_SNP   : logi(0) 
#>   .. ..$ is_CG_SNP   : logi(0) 
#>   .. ..$ is_other_SNP: logi(0) 
#>   .. ..$ rule2_check : logi(0) 
#>   .. ..$ rule3_check : logi(0) 
#>   .. ..$ rule4_check : logi(0) 
#>   .. ..$ rule5_check : logi(0) 
#>   .. ..$ violations  : chr(0) 
#>  $ results   :Classes 'data.table' and 'data.frame': 60 obs. of  3 variables:
#>   ..$ probeset_id    : chr [1:60] "SNP1" "SNP1" "SNP1" "SNP10" ...
#>   ..$ Sample_ID      : chr [1:60] "Sample1" "Sample2" "Sample3" "Sample1" ...
#>   ..$ allele_genotype: chr [1:60] "T/T" "G/G" "G/G" "T/T" ...
#>   ..- attr(*, ".internal.selfref")=<pointer: 0x5da17a43e1a0>
```

The
[`genotype2allele()`](https://labeofd.github.io/SNPutils/reference/genotype2allele.md)
function returns a list with two components:

- `validation`: Contains validation results and rule violations
- `results`: Contains the converted genotype data

Let’s examine the conversion results:

``` r

# Look at the first few rows of the results
head(results$results)
#>    probeset_id Sample_ID allele_genotype
#>         <char>    <char>          <char>
#> 1:        SNP1   Sample1             T/T
#> 2:        SNP1   Sample2             G/G
#> 3:        SNP1   Sample3             G/G
#> 4:       SNP10   Sample1             T/T
#> 5:       SNP10   Sample2             T/C
#> 6:       SNP10   Sample3             C/C
str(results)
#> List of 2
#>  $ validation:List of 2
#>   ..$ allele_validation: tibble [20 × 12] (S3: tbl_df/tbl/data.frame)
#>   .. ..$ probeset_id : chr [1:20] "SNP1" "SNP10" "SNP11" "SNP12" ...
#>   .. ..$ allele_a    : chr [1:20] "T" "T" "-" "-" ...
#>   .. ..$ allele_b    : chr [1:20] "G" "C" "A" "G" ...
#>   .. ..$ is_indel    : logi [1:20] FALSE FALSE TRUE TRUE TRUE TRUE ...
#>   .. ..$ is_multibase: logi [1:20] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>   .. ..$ is_AT_SNP   : logi [1:20] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>   .. ..$ is_CG_SNP   : logi [1:20] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>   .. ..$ is_other_SNP: logi [1:20] TRUE TRUE FALSE FALSE FALSE FALSE ...
#>   .. ..$ rule2_check : logi [1:20] TRUE TRUE TRUE TRUE TRUE TRUE ...
#>   .. ..$ rule3_check : logi [1:20] TRUE TRUE TRUE TRUE TRUE TRUE ...
#>   .. ..$ rule4_check : logi [1:20] TRUE TRUE TRUE TRUE TRUE TRUE ...
#>   .. ..$ rule5_check : logi [1:20] TRUE TRUE TRUE TRUE TRUE TRUE ...
#>   ..$ rule_violations  : tibble [0 × 13] (S3: tbl_df/tbl/data.frame)
#>   .. ..$ probeset_id : chr(0) 
#>   .. ..$ allele_a    : chr(0) 
#>   .. ..$ allele_b    : chr(0) 
#>   .. ..$ is_indel    : logi(0) 
#>   .. ..$ is_multibase: logi(0) 
#>   .. ..$ is_AT_SNP   : logi(0) 
#>   .. ..$ is_CG_SNP   : logi(0) 
#>   .. ..$ is_other_SNP: logi(0) 
#>   .. ..$ rule2_check : logi(0) 
#>   .. ..$ rule3_check : logi(0) 
#>   .. ..$ rule4_check : logi(0) 
#>   .. ..$ rule5_check : logi(0) 
#>   .. ..$ violations  : chr(0) 
#>  $ results   :Classes 'data.table' and 'data.frame': 60 obs. of  3 variables:
#>   ..$ probeset_id    : chr [1:60] "SNP1" "SNP1" "SNP1" "SNP10" ...
#>   ..$ Sample_ID      : chr [1:60] "Sample1" "Sample2" "Sample3" "Sample1" ...
#>   ..$ allele_genotype: chr [1:60] "T/T" "G/G" "G/G" "T/T" ...
#>   ..- attr(*, ".internal.selfref")=<pointer: 0x5da17a43e1a0>
```

For each genotype, the function has created an `allele_genotype` showing
the actual nucleotide alleles.

## Validating Allele Assignments

SNPutils automatically validates allele assignments according to
standard rules:

**Rule 1**: SNPs are fixed on the forward strand of the design-time
reference genome **Rule 2**: For AT/CG SNPs, alleles should be in
alphabetical order **Rule 3**: For other SNPs, Allele.A should be A or
T, and Allele.B should be C or G **Rule 4**: For indels, Allele.B should
not be a deletion marker **Rule 5**: For multi-base alleles, alleles
should be in alphabetical order

Let’s check if any validation issues were found:

``` r

# Check for validation issues
if (!is.null(results$validation$rule_violations) && nrow(results$validation$rule_violations) > 0) {
  head(results$validation$rule_violations)
} else {
  cat("No validation issues found\n")
}
#> No validation issues found
```

##### Updated function: `genotype2allelev2()`

The package also includes an updated version with additional features:

``` r

# Convert genotypes to alleles using enhanced function
results_v2 <- genotype2allelev2(example_genotypes, example_annotations, verbose = FALSE)

# View the structure of the results
str(results_v2, max.level = 2)
#> List of 2
#>  $ validation:List of 2
#>   ..$ allele_validation: tibble [20 × 12] (S3: tbl_df/tbl/data.frame)
#>   ..$ rule_violations  : tibble [0 × 13] (S3: tbl_df/tbl/data.frame)
#>  $ results   :Classes 'data.table' and 'data.frame': 60 obs. of  3 variables:
#>   ..$ probeset_id    : chr [1:60] "SNP1" "SNP1" "SNP1" "SNP10" ...
#>   ..$ Sample_ID      : chr [1:60] "Sample1" "Sample2" "Sample3" "Sample1" ...
#>   ..$ allele_genotype: chr [1:60] "T/T" "G/G" "G/G" "T/T" ...
#>   ..- attr(*, ".internal.selfref")=<pointer: 0x5da17a43e1a0>
```

**Key improvements in v2:** - Space-to-dash conversion for alleles -
Missing genotype handling (-1 → “–”) - Extended indel detection for
multi-character alleles - Improved validation and error handling

Let’s examine the conversion results:

``` r

# Look at the first few rows of the results (using v2)
head(results_v2$results)
#>    probeset_id Sample_ID allele_genotype
#>         <char>    <char>          <char>
#> 1:        SNP1   Sample1             T/T
#> 2:        SNP1   Sample2             G/G
#> 3:        SNP1   Sample3             G/G
#> 4:       SNP10   Sample1             T/T
#> 5:       SNP10   Sample2             T/C
#> 6:       SNP10   Sample3             C/C
```

For each genotype, the function has created an `allele_genotype` showing
the actual nucleotide alleles.

#### Validating Allele Assignments

SNPutils automatically validates allele assignments according to
standard rules:

- **Rule 1**: SNPs are fixed on the forward strand of the design-time
  reference genome
- **Rule 2**: For AT/CG SNPs, alleles should be in alphabetical order
- **Rule 3**: For other SNPs, Allele.A should be A or T, and Allele.B
  should be C or G
- **Rule 4**: For indels, Allele.B should not be a deletion marker
- **Rule 5**: For multi-base alleles, alleles should be in alphabetical
  order

Let’s check if any validation issues were found:

``` r

# Check for validation issues
if (!is.null(results_v2$validation$rule_violations) &&
    nrow(results_v2$validation$rule_violations) > 0) {
  head(results_v2$validation$rule_violations)
} else {
  cat("No validation issues found\n")
}
#> No validation issues found
```

## Converting to TYP Format

The
[`allele2typ()`](https://labeofd.github.io/SNPutils/reference/allele2typ.md)
function converts the results to TYP format:

``` r

# Create a mock Axiom calls file for demonstration
temp_calls_file <- tempfile(pattern = "axiom.report", fileext = ".txt")
calls_content <- c(
  "#%create_date=2025-01-15 14:30:45",
  "#%guid=12345678-1234-1234-1234-123456789012",
  "#%affymetrix-algorithm-param-apt-time-str=Wed Jan 15 14:30:45 2025",
  "#%affymetrix-algorithm-param-apt-version=1.21.0",
  "#%affymetrix-algorithm-name=apt-genotype-axiom",
  "probeset_id\tsample1\tsample2",
  "SNP_001\t2\t1",
  "SNP_002\t1\t2"
)
writeLines(calls_content, temp_calls_file)

# Convert to TYP format using the mock Axiom report file
typ_result <- allele2typ(
  conversion_results = results,
  calls_file_path = temp_calls_file
)

# View the structure of the TYP result
str(typ_result, max.level = 1)
#> List of 5
#>  $ data       :Classes 'data.table' and 'data.frame':    60 obs. of  4 variables:
#>   ..- attr(*, ".internal.selfref")=<pointer: 0x5da17a43e1a0> 
#>  $ formatted  : tibble [70 × 1] (S3: tbl_df/tbl/data.frame)
#>  $ header_info: tibble [7 × 2] (S3: tbl_df/tbl/data.frame)
#>  $ file_path  : NULL
#>  $ log_content: chr [1:10] "=== allele2typ function started at 2026-12-02 00:19:24 ===" "Input validation completed" "Column validation completed" "Data processing completed" ...
```

The
[`allele2typ()`](https://labeofd.github.io/SNPutils/reference/allele2typ.md)
function returns a comprehensive list with:

- `data`: Clean processed data (Sample_ID without .CEL, SNP_Name,
  alleles)
- `formatted`: Complete formatted output with headers for file writing
- `header_info`: Metadata information (processing date, counts, etc.)
- `file_path`: Path to saved file (if save_file = TRUE)
- `log_content`: Detailed processing logs

``` r

# View the processed data
head(typ_result$data)
#>    Sample Name SNP Name Allele1-Fwd Allele2-Fwd
#>         <char>   <char>      <char>      <char>
#> 1:     Sample1     SNP1           T           T
#> 2:     Sample1    SNP10           T           T
#> 3:     Sample1    SNP11           D           D
#> 4:     Sample1    SNP12           D           I
#> 5:     Sample1    SNP13           D           I
#> 6:     Sample1    SNP14           D           I
```

``` r

# View the header information
print(typ_result$header_info)
#> # A tibble: 7 × 2
#>   Parameter       Value              
#>   <chr>           <chr>              
#> 1 GSGT Version    2.0000             
#> 2 Processing Date 01/15/2025 14:30 PM
#> 3 Content         ,Axiom_Genofil2.r1 
#> 4 Num SNPs        20                 
#> 5 Total SNPs      20                 
#> 6 Num Samples     3                  
#> 7 Total Samples   3
```

``` r

# View the first few lines of the formatted output
head(typ_result$formatted, 15)
#> # A tibble: 15 × 1
#>    V1                                          
#>    <chr>                                       
#>  1 [Header]                                    
#>  2 GSGT Version,2.0000                         
#>  3 Processing Date,01/15/2025 14:30 PM         
#>  4 Content,,Axiom_Genofil2.r1                  
#>  5 Num SNPs,20                                 
#>  6 Total SNPs,20                               
#>  7 Num Samples,3                               
#>  8 Total Samples,3                             
#>  9 [Data]                                      
#> 10 Sample Name,SNP Name,Allele1-Fwd,Allele2-Fwd
#> 11 Sample1,SNP1,T,T                            
#> 12 Sample1,SNP10,T,T                           
#> 13 Sample1,SNP11,D,D                           
#> 14 Sample1,SNP12,D,I                           
#> 15 Sample1,SNP13,D,I
```

## Handling Special Cases

#### Missing Genotypes

The enhanced function handles missing genotypes (-1) gracefully:

``` r

# Create test data with missing genotype
test_genotypes <- data.frame(
  probeset_id = "SNP1",
  Sample1 = -1
)

test_annotations <- data.frame(
  Probe.Set.ID = "SNP1",
  Chromosome = "1",
  Physical.Position = 1000,
  Allele.A = "A",
  Allele.B = "G"
)

# Convert with missing genotype
result_missing <- genotype2allelev2(test_genotypes, test_annotations, verbose = FALSE)
result_missing$results
#>    probeset_id Sample_ID allele_genotype
#>         <char>    <char>          <char>
#> 1:        SNP1   Sample1               -
```

## Handling Indels

Let’s focus on how SNPutils handles indels:

``` r

# Filter for indels (SNP11-SNP20 in our example data)
indel_results <- subset(results$results, grepl("SNP1[1-9]|SNP20", probeset_id))
head(indel_results)
#>    probeset_id Sample_ID allele_genotype
#>         <char>    <char>          <char>
#> 1:       SNP11   Sample1             D/D
#> 2:       SNP11   Sample2             I/I
#> 3:       SNP11   Sample3             D/D
#> 4:       SNP12   Sample1             D/I
#> 5:       SNP12   Sample2             D/D
#> 6:       SNP12   Sample3             D/I
```

``` r

# Filter for indels (SNP11-SNP20 in our example data)
indel_results <- subset(results_v2$results, grepl("SNP1[1-9]|SNP20", probeset_id))
head(indel_results)
#>    probeset_id Sample_ID allele_genotype
#>         <char>    <char>          <char>
#> 1:       SNP11   Sample1             D/D
#> 2:       SNP11   Sample2             I/I
#> 3:       SNP11   Sample3             D/D
#> 4:       SNP12   Sample1             D/I
#> 5:       SNP12   Sample2             D/D
#> 6:       SNP12   Sample3             D/I
```

For indels, the genotype codes are interpreted as:

- 0: D/D (homozygous deletion)
- 1: D/I (heterozygous deletion/insertion)
- 2: I/I (homozygous insertion)

### Function Comparison

| Feature | [`genotype2allele()`](https://labeofd.github.io/SNPutils/reference/genotype2allele.md) | [`genotype2allelev2()`](https://labeofd.github.io/SNPutils/reference/genotype2allelev2.md) |
|----|----|----|
| Basic conversion | ✓ | ✓ |
| Validation | ✓ | ✓ |
| Missing genotype handling | Limited | ✓ (-1 → “–”) |
| Space-to-dash conversion | ✗ | ✓ |
| Extended indel detection | Basic | ✓ (multi-character) |
| Error handling | Basic | Basic |
| Performance | Standard | Standard |

## Working with Your Own Data

To use SNPutils with your own data, follow these steps:

1.  Read Your Genotype Data Use
    [`readr::read_delim()`](https://readr.tidyverse.org/reference/read_delim.html)
    or similar to read your genotype data, especially if you need to
    skip header lines:

``` r

# Read genotype data
genotype_data <- read_delim(
  "path/to/genotype.txt",
  delim = "\t",
  skip = 583,  # Adjust based on your file structure
  col_names = TRUE
)

# Read annotation data
annotation_data <- read.table(
  "path/to/annotation.csv",
  header = TRUE,
  sep = ","
)
```

2.  Check and Prepare Your Data

Ensure your data has the required column names:

``` r

# For genotype data, ensure there's a column named "probeset_id"
if (!"probeset_id" %in% colnames(genotype_data)) {
  # Rename the appropriate column
  genotype_data <- rename(genotype_data, probeset_id = your_id_column_name)
}

# For annotation data, ensure there are columns named "Probe.Set.ID", "Allele.A", and "Allele.B"
required_cols <- c("Probe.Set.ID", "Allele.A", "Allele.B")
missing_cols <- required_cols[!required_cols %in% colnames(annotation_data)]
if (length(missing_cols) > 0) {
  stop("Required columns missing from annotation data: ",
       paste(missing_cols, collapse = ", "))
}
```

3.  Process Your Data Convert genotypes to alleles:

``` r

# Convert genotypes to alleles
results <- genotype2allele(genotype_data, annotation_data)

# Check for validation issues
if (nrow(results$validation$rule_violations) > 0) {
  print(paste("Found", nrow(results$validation$rule_violations), "validation issues"))
  head(results$validation$rule_violations)
}

# Convert to TYP format
typ_format <- allele2typ(results)
```

Using the updated function
[`genotype2allelev2()`](https://labeofd.github.io/SNPutils/reference/genotype2allelev2.md):

``` r

# Convert genotypes to alleles using enhanced function
results <- genotype2allelev2(genotype_data, annotation_data)

# Check for validation issues
if (nrow(results$validation$rule_violations) > 0) {
  print(paste("Found", nrow(results$validation$rule_violations), "validation issues"))
  head(results$validation$rule_violations)
}

# Convert to TYP format
typ_format <- allele2typ(results)
```

4.  Save Your Results Write the results to a file:

``` r

# Write TYP format to a file
write.csv(typ_format, "output_typ.csv", row.names = FALSE)
```
