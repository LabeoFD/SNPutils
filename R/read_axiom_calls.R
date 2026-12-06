#' Read an Axiom Calls File
#'
#' Reads an AxiomGT1.calls.txt file, skipping the Affymetrix header lines
#' starting with "#", and returns the genotype table.
#'
#' @param calls_file Character string specifying the path to the AxiomGT1.calls.txt file.
#'
#' @return A tibble with a probeset_id column and one column per sample (CEL file),
#'   with genotype codes (0, 1, 2, -1).
#'
#' @details
#' The function performs the following key operations:
#' - Validates that the file exists
#' - Counts the header lines starting with "#", however many there are
#' - Reads the tab-delimited table that follows the header
#' - Removes stray spaces from column names
#'
#' @examples
#' \dontrun{
#' genotype_data <- read_axiom_calls("path/to/AxiomGT1.calls.txt")
#'
#' # Number of samples and markers
#' sum(grepl("\\.CEL$", names(genotype_data)))
#' nrow(genotype_data)
#' }
#'
#' @seealso
#' \code{\link{process_axiom_run}} to run the full pipeline from a run folder
#'
#' @importFrom readr read_delim
#' @importFrom stringr str_trim
#' @importFrom dplyr rename_with
#'
#' @export
read_axiom_calls <- function(calls_file) {
  
  # Input validation
  if (!is.character(calls_file) || length(calls_file) != 1 || is.na(calls_file)) {
    stop("Calls file must be a single character string")
  }
  
  if (!file.exists(calls_file)) {
    stop("Calls file does not exist: ", calls_file)
  }
  
  header <- read_header_lines(calls_file)
  
  if (!header$has_data) {
    stop("No data found in calls file: ", calls_file)
  }
  
  genotype_data <- read_delim(
    calls_file,
    delim = "\t",
    skip = length(header$lines),
    col_names = TRUE,
    show_col_types = FALSE
  )
  
  # readr already removes a byte order mark; also trim stray spaces
  genotype_data <- genotype_data %>%
    rename_with(str_trim)
  
  if (!"probeset_id" %in% names(genotype_data)) {
    stop("Missing column: probeset_id\nAvailable: ",
         paste(head(names(genotype_data), 5), collapse = ", "))
  }
  
  return(genotype_data)
}

read_header_lines <- function(file_path) {
  # Read lines until the first line not starting with "#"
  con <- file(file_path, "r")
  on.exit(close(con))
  
  header_lines <- character(0)
  has_data <- FALSE
  
  repeat {
    line <- readLines(con, n = 1, warn = FALSE)
    if (length(line) == 0) {
      break
    }
    if (!startsWith(line, "#")) {
      has_data <- TRUE
      break
    }
    header_lines <- c(header_lines, line)
  }
  
  return(list(lines = header_lines, has_data = has_data))
}