#' Rename a File with the Report Date and a Sequence Number
#'
#' Renames a .txt or .csv file to name_DDMMYY_XX.ext, where DDMMYY is the
#' processing date read from an Axiom GT report and XX is the next free
#' sequence number (01 to 99).
#'
#' @param report_path Character string specifying the path to the AxiomGT1.report.txt file
#'   from which the processing date will be extracted. This file must contain the
#'   Affymetrix timestamp header line.
#' @param file_path Character string specifying the path to the .txt or .csv file to rename.
#'
#' @return Invisibly, a character string with the new file path, or file_path unchanged
#'   if the file was not renamed.
#'
#' @details
#' The function performs the following key operations:
#' - Validates that both files exist and that the file is .txt or .csv
#' - Extracts the processing date from the report header (DDMMYY format)
#' - Finds the highest sequence number already used for the same name, date and
#'   extension in the folder, and uses the next one
#' - Renames the file, or copies it and removes the original if renaming fails
#'   (e.g. across disks or network shares)
#'
#' The file is left unchanged when:
#' \itemize{
#'   \item no date is found in the report, or the date cannot be parsed
#'   \item the file name already ends with _DDMMYY_XX
#' }
#'
#' @section File Output:
#' Files are renamed with the naming convention:
#' - "name_DDMMYY_XX.ext"
#' Where DDMMYY is the processing date and XX is the sequence number (01-99).
#' Only files with exactly two digits are counted, and the extension case is ignored.
#' An error is raised when sequence 99 is already used.
#'
#' @examples
#' \dontrun{
#' # Write sample IDs and rename the file with the report date
#' readr::write_lines(c("S.2026.53448-6.CEL", "S.2026.62841-1.CEL"), "idecha.txt")
#' rename_with_date_seq("path/to/AxiomGT1.report.txt", "idecha.txt")
#' # Renamed: idecha.txt -> idecha_261126_01.txt
#'
#' # A second run on the same date gets the next sequence number
#' readr::write_lines(c("S.2026.53448-6.CEL", "S.2026.62841-1.CEL"), "idecha.txt")
#' rename_with_date_seq("path/to/AxiomGT1.report.txt", "idecha.txt")
#' # Renamed: idecha.txt -> idecha_261126_02.txt
#' }
#'
#' @seealso
#' \code{\link{create_com_file}} which uses the same date and sequence naming
#'
#' @importFrom stringr str_detect str_match str_escape regex
#' @importFrom crayon red green yellow
#'
#' @export
rename_with_date_seq <- function(report_path, file_path) {

  # Input validation
  if (!is.character(report_path) || length(report_path) != 1 || is.na(report_path)) {
    stop("Report path must be a single character string")
  }

  if (!is.character(file_path) || length(file_path) != 1 || is.na(file_path)) {
    stop("File path must be a single character string")
  }

  if (!file.exists(report_path)) {
    stop("Report file does not exist: ", report_path)
  }

  if (!file.exists(file_path)) {
    stop("File to rename does not exist: ", file_path)
  }

  ext <- tools::file_ext(file_path)
  base <- tools::file_path_sans_ext(basename(file_path))
  dir_path <- dirname(file_path)

  if (!tolower(ext) %in% c("csv", "txt")) {
    stop("Only .csv and .txt files are supported: ", basename(file_path))
  }

  # Extract date from the report
  lines <- readLines(report_path, warn = FALSE, encoding = "UTF-8")
  date <- extract_date(lines)$date

  if (is.null(date)) {
    cat(red("File not renamed:", basename(file_path), "\n"))
    return(invisible(file_path))
  }

  # Skip files already named with date and sequence
  if (str_detect(base, paste0("_", date, "_\\d{2}$"))) {
    cat(yellow("File name already contains date and sequence, not renamed\n"))
    return(invisible(file_path))
  }

  sequence_num <- get_rename_sequence_number(base, date, ext, dir_path)
  if (sequence_num > 99) {
    stop("Maximum of 99 files reached for ", base, "_", date, " in ", dir_path,
         ". Move or delete old files to rename again.")
  }

  new_path <- file.path(dir_path, sprintf("%s_%s_%02d.%s", base, date, sequence_num, ext))

  if (file.exists(new_path)) {
    cat(red("Target already exists:", basename(new_path), "\n"))
    return(invisible(file_path))
  }

  # Copy and remove the original if renaming fails (e.g. across disks)
  renamed <- file.rename(file_path, new_path)
  if (!renamed) {
    renamed <- file.copy(file_path, new_path) && file.remove(file_path)
  }

  if (!renamed) {
    cat(red("Rename failed:", basename(file_path), "\n"))
    return(invisible(file_path))
  }

  cat("Renamed:", green(basename(file_path)), "->", green(basename(new_path)), "\n")
  return(invisible(new_path))
}

get_rename_sequence_number <- function(base, date, ext, dir_path) {
  pattern <- paste0("^", str_escape(base), "_", date, "_(\\d{2})\\.", str_escape(ext), "$")
  existing_files <- list.files(dir_path, pattern = pattern, ignore.case = TRUE)

  if (length(existing_files) == 0) {
    return(1)
  }

  sequences <- existing_files %>%
    str_match(regex(pattern, ignore_case = TRUE)) %>%
    .[, 2] %>%
    as.numeric()

  sequences <- sequences[sequences >= 1]
  if (length(sequences) == 0) {
    return(1)
  }

  next_seq <- max(sequences) + 1
  return(next_seq)
}
