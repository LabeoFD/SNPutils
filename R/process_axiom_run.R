#' Process an Axiom Genotyping Run
#'
#' Runs the full pipeline for one Axiom run: reads the calls, converts genotypes
#' to alleles, creates the TYP and COM files, and writes the sample ID file, all
#' with the same date and sequence number. The calls, report, annotation and
#' output locations can each be in a different folder.
#'
#' @param calls_file Character string specifying the path to the AxiomGT1.calls.txt file.
#'   If NULL (default), a file chooser opens in RStudio.
#' @param report_file Character string specifying the path to the AxiomGT1.report.txt file.
#'   If NULL (default), a file chooser opens in RStudio.
#' @param annotation_file Character string specifying the path to the Axiom
#'   annotation file (.annot.csv). Default is the SNPutils.annotation_file option;
#'   if that is not set, a file chooser opens in RStudio.
#' @param output_dir Character string specifying the output directory where the
#'   sample ID, TYP, COM and log files are saved. Created if it does not exist.
#'   If NULL (default), a folder chooser opens in RStudio.
#' @param ids_file Character string specifying the file name (not a path) of the
#'   sample ID file. The date and sequence number are added to it (default: "idecha.txt").
#' @param call_rate_threshold Numeric. Per-sample call rate threshold passed to
#'   \code{\link{create_com_file}}. Default is the SNPutils.call_rate_threshold
#'   option, or 0.95.
#' @param qc_threshold Numeric. Batch QC threshold passed to
#'   \code{\link{create_com_file}}. Default is the SNPutils.qc_threshold
#'   option, or 0.98 (lab standard).
#' @param keep_data Logical indicating whether to also return the genotype data,
#'   conversion results and TYP data (default: FALSE). These take about 1 GB of
#'   memory for 96 samples and 70,000 markers; the files on disk hold the same data.
#' @param run_name Character string used as the run name in messages
#'   (default: the name of the folder containing calls_file).
#'
#' @return Invisibly, a list with the following components:
#' \describe{
#'   \item{com}{All samples with call rate and PASS/FAIL status, from \code{\link{create_com_file}}}
#'   \item{qc_pass}{Logical, TRUE if the batch QC check passed}
#'   \item{files}{Character vector with the paths of all files saved}
#'   \item{ids_file}{Character string with the path to the sample ID file}
#'   \item{sequence_num}{Sequence number shared by all output files}
#' }
#' With keep_data = TRUE, also:
#' \describe{
#'   \item{genotype_data}{Tibble read from the calls file}
#'   \item{results}{Conversion results from \code{\link{genotype2allelev2}}}
#'   \item{typ}{Result from \code{\link{allele2typ}}}
#' }
#'
#' @details
#' The function performs the following key operations:
#' - Validates the input files, thresholds and ids_file before any work
#' - Extracts the processing date from the report and calls files, and stops if
#'   the report has no date
#' - Works out one sequence number for the sample ID, TYP and COM files, and
#'   stops if they would differ (e.g. after an incomplete run)
#' - Reads the calls file with \code{\link{read_axiom_calls}} and the annotation file
#' - Converts genotypes to alleles with \code{\link{genotype2allelev2}}
#' - Creates the TYP file with \code{\link{allele2typ}}
#' - Creates the COM file with \code{\link{create_com_file}}
#' - Writes the sample IDs (text after the last "_" of each sample column) last,
#'   so a failed run leaves no sample ID file behind
#' - Prints a summary: samples passing and failing, QC verdict and files saved
#'
#' @section Options:
#' Set these once, for example in your .Rprofile, so you do not repeat them:
#' - SNPutils.annotation_file: path to the annotation file
#' - SNPutils.call_rate_threshold: per-sample call rate threshold
#' - SNPutils.qc_threshold: batch QC threshold
#'
#' \preformatted{
#' options(
#'   SNPutils.annotation_file = "~/Documents/Axiom_Genofil2/Axiom_Genofil2.na35.r1.a1.annot.csv",
#'   SNPutils.qc_threshold = 0.98
#' )
#' }
#'
#' @section File Output:
#' All files are saved in output_dir with the same DDMMYY and XX:
#' - Sample IDs: "idecha_DDMMYY_XX.txt"
#' - TYP: "IFCE_LFR9_TYPEQ60v2_DDMMYY_XX.csv" and its log
#' - COM: "IFCE_LFR9_COMEQv1_DDMMYY_XX.csv" and its log
#' Where DDMMYY is the processing date and XX is the sequence number (01-99).
#'
#' If a run stops halfway, some files may already exist with the new sequence
#' number. The next run then stops and lists the numbers found: move or delete
#' the files from the incomplete run and run again.
#'
#' @examples
#' \dontrun{
#' # Choose the files with the mouse (RStudio)
#' run <- process_axiom_run()
#'
#' # Or give the paths
#' run <- process_axiom_run(
#'   calls_file = "~/Documents/2026/261202_GENOFIL2_5/AxiomGT1.calls.txt",
#'   report_file = "~/Documents/2026/261202_GENOFIL2_5/AxiomGT1.report.txt",
#'   annotation_file = "~/Documents/Axiom_Genofil2/Axiom_Genofil2.na35.r1.a1.annot.csv",
#'   output_dir = "~/Documents/2026/TYP-COM",
#'   qc_threshold = 0.98
#' )
#'
#' # Access results
#' run$com
#' run$qc_pass
#' run$files
#' }
#'
#' @seealso
#' \code{\link{read_axiom_calls}}, \code{\link{genotype2allelev2}},
#' \code{\link{allele2typ}}, \code{\link{create_com_file}}
#'
#' @importFrom stringr str_detect str_replace str_escape str_match regex
#' @importFrom readr write_lines
#' @importFrom crayon bold green red yellow
#' @importFrom utils read.csv
#'
#' @export
process_axiom_run <- function(calls_file = NULL,
                              report_file = NULL,
                              annotation_file = getOption("SNPutils.annotation_file"),
                              output_dir = NULL,
                              ids_file = "idecha.txt",
                              call_rate_threshold = getOption("SNPutils.call_rate_threshold", 0.95),
                              qc_threshold = getOption("SNPutils.qc_threshold", 0.98),
                              keep_data = FALSE,
                              run_name = basename(dirname(calls_file))) {
  
  # Ask for missing paths with a file chooser (RStudio only)
  calls_file <- choose_path(calls_file, "calls_file", "Select AxiomGT1.calls.txt")
  report_file <- choose_path(report_file, "report_file", "Select AxiomGT1.report.txt",
                             start = dirname(calls_file))
  annotation_file <- choose_path(annotation_file, "annotation_file",
                                 "Select the annotation file (.annot.csv)")
  output_dir <- choose_path(output_dir, "output_dir", "Select the output folder",
                            start = dirname(calls_file), folder = TRUE)
  
  # Input validation
  paths <- list(calls_file = calls_file, report_file = report_file,
                annotation_file = annotation_file, output_dir = output_dir)
  
  for (arg in names(paths)) {
    value <- paths[[arg]]
    if (!is.character(value) || length(value) != 1 || is.na(value) || value == "") {
      stop(arg, " must be a single character string")
    }
  }
  
  input_files <- c(calls = calls_file, report = report_file, annotation = annotation_file)
  missing_files <- input_files[!file.exists(input_files)]
  
  if (length(missing_files) > 0) {
    stop("Missing files:\n",
         paste0("  ", names(missing_files), ": ", missing_files, collapse = "\n"))
  }
  
  folders <- input_files[dir.exists(input_files)]
  
  if (length(folders) > 0) {
    stop("These paths are folders, not files:\n",
         paste0("  ", names(folders), ": ", folders, collapse = "\n"))
  }
  
  if (!is.logical(keep_data) || length(keep_data) != 1 || is.na(keep_data)) {
    stop("keep_data must be TRUE or FALSE")
  }
  
  if (!is.character(run_name) || length(run_name) != 1 || is.na(run_name)) {
    stop("run_name must be a single character string")
  }
  
  if (!is.numeric(call_rate_threshold) || length(call_rate_threshold) != 1 ||
      call_rate_threshold < 0 || call_rate_threshold > 1) {
    stop("Call rate threshold must be between 0 and 1")
  }
  
  if (!is.numeric(qc_threshold) || length(qc_threshold) != 1 ||
      qc_threshold < 0 || qc_threshold > 1) {
    stop("QC threshold must be between 0 and 1")
  }
  
  if (!is.character(ids_file) || length(ids_file) != 1 || is.na(ids_file) ||
      ids_file == "" || basename(ids_file) != ids_file) {
    stop("ids_file must be a file name, not a path: ", ids_file)
  }
  
  cat("\n", bold("Processing run:"), green(run_name), "\n")
  cat("Calls:", calls_file, "\n")
  cat("Report:", report_file, "\n")
  cat("Output:", output_dir, "\n\n")
  
  # Extract dates before any work
  report_date <- extract_date(readLines(report_file, warn = FALSE, encoding = "UTF-8"))$date
  if (is.null(report_date)) {
    stop("No date found in report file: ", report_file,
         ". Output files cannot be named without a date.")
  }
  
  calls_date <- extract_date(read_header_lines(calls_file)$lines)$date
  if (is.null(calls_date)) {
    stop("No date found in calls file: ", calls_file,
         ". The TYP file cannot be named without a date.")
  }
  
  if (calls_date != report_date) {
    warning("Calls file date (", calls_date, ") differs from report date (",
            report_date, "): TYP and COM files will have different dates")
  }
  
  # One sequence number for all output files
  ids_base <- tools::file_path_sans_ext(ids_file)
  ids_ext <- tools::file_ext(ids_file)
  if (ids_ext == "") {
    ids_ext <- "txt"
  }
  
  sequences <- c(
    ids = get_output_sequence_number(
      paste0("^", str_escape(ids_base), "_%s_(\\d{2})\\.", str_escape(ids_ext), "$"),
      report_date, output_dir
    ),
    TYP = get_output_sequence_number(
      "^IFCE_LFR9_TYPEQ60v2_%s_(\\d{2})(\\.csv|_log\\.txt)$",
      calls_date, output_dir
    ),
    COM = get_output_sequence_number(
      "^IFCE_LFR9_COMEQv1_%s_(\\d{2})(\\.csv|_log\\.txt)$",
      report_date, output_dir
    )
  )
  
  if (length(unique(sequences)) > 1) {
    stop("Output files would get different sequence numbers (",
         paste(names(sequences), sprintf("%02d", sequences), collapse = ", "),
         ") in ", output_dir,
         ". A previous run probably stopped halfway: move or delete its files and run again.")
  }
  
  sequence_num <- sequences[[1]]
  if (sequence_num > 99) {
    stop("Maximum of 99 files reached for date ", report_date, " in ", output_dir,
         ". Move or delete old files to save again.")
  }
  
  cat("Sequence number:", green(sprintf("%02d", sequence_num)), "\n")
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat("Created directory:", output_dir, "\n")
  }
  
  # Read genotypes
  genotype_data <- read_axiom_calls(calls_file)
  cat("Samples:", green(sum(str_detect(names(genotype_data), "(?i)\\.cel$"))), "\n")
  cat("Markers:", green(nrow(genotype_data)), "\n\n")
  
  # Sample IDs: text after the last "_" of each sample column
  sample_cols <- setdiff(names(genotype_data), "probeset_id")
  no_underscore <- sample_cols[!str_detect(sample_cols, "_")]
  
  if (length(no_underscore) > 0) {
    warning("Sample columns without '_', full name used as ID: ",
            paste(no_underscore, collapse = ", "))
  }
  
  ids <- str_replace(sample_cols, "^.*_([^_]+)$", "\\1")
  
  # Read annotation
  annotation_data <- read.csv(
    annotation_file,
    comment.char = "#",
    stringsAsFactors = FALSE
  )
  
  # Convert genotypes to alleles
  results <- genotype2allelev2(genotype_data, annotation_data)
  
  # Create TYP file
  typ <- allele2typ(
    results,
    calls_file,
    output_dir = output_dir,
    save_file = TRUE,
    save_log = TRUE
  )
  
  # Create COM file
  com <- create_com_file(
    report_file,
    call_rate_threshold = call_rate_threshold,
    qc_threshold = qc_threshold,
    save_file = TRUE,
    output_dir = output_dir,
    save_log = TRUE
  )
  
  # Write sample IDs last, so a failed run leaves no sample ID file
  ids_path <- file.path(output_dir, sprintf("%s_%s_%02d.%s", ids_base, report_date,
                                            sequence_num, ids_ext))
  write_lines(ids, ids_path)
  cat("Sample IDs saved:", green(basename(ids_path)), "\n")
  
  # Check that all files share the sequence number
  expected_files <- c(
    sprintf("IFCE_LFR9_TYPEQ60v2_%s_%02d.csv", calls_date, sequence_num),
    sprintf("IFCE_LFR9_COMEQv1_%s_%02d.csv", report_date, sequence_num)
  )
  not_found <- expected_files[!file.exists(file.path(output_dir, expected_files))]
  
  if (length(not_found) > 0) {
    warning("Expected output files not found: ", paste(not_found, collapse = ", "))
  }
  
  # Summary
  output_files <- c(
    basename(ids_path),
    sprintf("IFCE_LFR9_TYPEQ60v2_%s_%02d.csv", calls_date, sequence_num),
    sprintf("IFCE_LFR9_TYPEQ60v2_%s_%02d_log.txt", calls_date, sequence_num),
    sprintf("IFCE_LFR9_COMEQv1_%s_%02d.csv", report_date, sequence_num),
    sprintf("IFCE_LFR9_COMEQv1_%s_%02d_log.txt", report_date, sequence_num)
  )
  output_files <- file.path(output_dir, output_files)
  output_files <- output_files[file.exists(output_files)]
  
  qc <- print_run_summary(com, qc_threshold, run_name, output_dir, output_files)
  
  run <- list(
    com = com,
    qc_pass = qc$pass,
    files = output_files,
    ids_file = ids_path,
    sequence_num = sequence_num
  )
  
  # Large objects (about 1 GB for 96 samples x 70,000 markers) only on request
  if (keep_data) {
    run$genotype_data <- genotype_data
    run$results <- results
    run$typ <- typ
  }
  
  return(invisible(run))
}

get_output_sequence_number <- function(pattern_template, date, output_dir) {
  dir_path <- path.expand(output_dir)
  
  if (!dir.exists(dir_path)) {
    return(1)
  }
  
  pattern <- sub("%s", date, pattern_template, fixed = TRUE)
  existing_files <- list.files(dir_path, pattern = pattern, ignore.case = TRUE)
  
  if (length(existing_files) == 0) {
    return(1)
  }
  
  sequences <- existing_files %>%
    str_match(regex(pattern, ignore_case = TRUE)) %>%
    .[, 2] %>%
    as.numeric()
  
  next_seq <- max(sequences, na.rm = TRUE) + 1
  return(next_seq)
}

choose_path <- function(value, arg, caption, start = getwd(), folder = FALSE) {
  if (!is.null(value)) {
    return(value)
  }
  
  can_choose <- interactive() &&
    requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable()
  
  if (!can_choose) {
    stop(arg, " is required. Give the path, or run in RStudio to choose it with the mouse.")
  }
  
  chosen <- if (folder) {
    rstudioapi::selectDirectory(caption = caption, path = start)
  } else {
    rstudioapi::selectFile(caption = caption, path = start)
  }
  
  if (is.null(chosen)) {
    stop("No ", arg, " selected: run cancelled")
  }
  
  return(chosen)
}

print_run_summary <- function(com, qc_threshold, run_name, output_dir, output_files) {
  total <- nrow(com)
  passing <- sum(com$Status == "PASS")
  failing <- total - passing
  
  passing_mean <- if (passing > 0) {
    mean(com$`Call Rate`[com$Status == "PASS"], na.rm = TRUE)
  } else {
    0
  }
  qc_pass <- passing > 0 && passing_mean >= qc_threshold
  
  qc_label <- if (qc_pass) green(bold("PASS")) else red(bold("FAIL"))
  
  cat("\n===============================================\n")
  cat(bold("Run complete:"), green(run_name), "\n")
  cat("Samples:", total, "(", green(paste(passing, "PASS")), ",", 
      red(paste(failing, "FAIL")), ")\n")
  cat("QC check:", qc_label, "(", round(passing_mean * 100, 1), "% vs",
      round(qc_threshold * 100, 1), "%)\n")
  cat("Files saved in", output_dir, ":\n")
  cat(paste0("  ", basename(output_files), collapse = "\n"), "\n")
  cat("===============================================\n\n")
  
  return(invisible(list(pass = qc_pass, passing_mean = passing_mean)))
}