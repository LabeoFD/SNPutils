test_that("rename_with_date_seq renames with date and sequence 01", {
  # Create test report and file
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines(c(
    "#%affymetrix-algorithm-param-apt-time-str=Thu Nov 26 10:23:45 2026",
    "cel_files\tcall_rate",
    "sample1.CEL\t99.1"
  ), report_file)

  test_file <- file.path(test_dir, "idecha.txt")
  writeLines("S.2026.53448-6.CEL", test_file)

  result <- rename_with_date_seq(report_file, test_file)

  # Test new name and content
  expect_equal(basename(result), "idecha_261126_01.txt")
  expect_true(file.exists(result))
  expect_false(file.exists(test_file))
  expect_equal(readLines(result), "S.2026.53448-6.CEL")

  # Clean up
  unlink(test_dir, recursive = TRUE)
})

test_that("rename_with_date_seq increments the sequence number", {
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines("#%affymetrix-algorithm-param-apt-time-str=Thu Nov 26 10:23:45 2026", report_file)

  test_file <- file.path(test_dir, "idecha.txt")

  writeLines("run1", test_file)
  result1 <- rename_with_date_seq(report_file, test_file)
  writeLines("run2", test_file)
  result2 <- rename_with_date_seq(report_file, test_file)
  writeLines("run3", test_file)
  result3 <- rename_with_date_seq(report_file, test_file)

  expect_equal(basename(result1), "idecha_261126_01.txt")
  expect_equal(basename(result2), "idecha_261126_02.txt")
  expect_equal(basename(result3), "idecha_261126_03.txt")

  unlink(test_dir, recursive = TRUE)
})

test_that("rename_with_date_seq continues after the highest sequence number", {
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines("#%affymetrix-algorithm-param-apt-time-str=Thu Nov 26 10:23:45 2026", report_file)

  # Existing files with a gap: _01 and _05
  writeLines("old", file.path(test_dir, "idecha_261126_01.txt"))
  writeLines("old", file.path(test_dir, "idecha_261126_05.txt"))

  test_file <- file.path(test_dir, "idecha.txt")
  writeLines("new", test_file)

  result <- rename_with_date_seq(report_file, test_file)
  expect_equal(basename(result), "idecha_261126_06.txt")

  # _98 gives _99
  writeLines("old", file.path(test_dir, "idecha_261126_98.txt"))
  writeLines("new", test_file)
  result <- rename_with_date_seq(report_file, test_file)
  expect_equal(basename(result), "idecha_261126_99.txt")

  unlink(test_dir, recursive = TRUE)
})

test_that("rename_with_date_seq stops after sequence 99", {
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines("#%affymetrix-algorithm-param-apt-time-str=Thu Nov 26 10:23:45 2026", report_file)

  writeLines("old", file.path(test_dir, "idecha_261126_99.txt"))

  test_file <- file.path(test_dir, "idecha.txt")
  writeLines("new", test_file)

  expect_error(
    rename_with_date_seq(report_file, test_file),
    "Maximum of 99 files reached"
  )

  # File should not be renamed
  expect_true(file.exists(test_file))
  expect_false(file.exists(file.path(test_dir, "idecha_261126_100.txt")))

  unlink(test_dir, recursive = TRUE)
})

test_that("rename_with_date_seq only counts matching files", {
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines("#%affymetrix-algorithm-param-apt-time-str=Thu Nov 26 10:23:45 2026", report_file)

  # None of these should be counted
  writeLines("x", file.path(test_dir, "idecha_011226_07.txt"))   # Other date
  writeLines("x", file.path(test_dir, "idecha_261126_08.csv"))   # Other extension
  writeLines("x", file.path(test_dir, "idecha_261126_9.txt"))    # One digit
  writeLines("x", file.path(test_dir, "idecha_261126_123.txt"))  # Three digits
  writeLines("x", file.path(test_dir, "other_261126_10.txt"))    # Other name

  test_file <- file.path(test_dir, "idecha.txt")
  writeLines("new", test_file)

  result <- rename_with_date_seq(report_file, test_file)
  expect_equal(basename(result), "idecha_261126_01.txt")

  unlink(test_dir, recursive = TRUE)
})

test_that("rename_with_date_seq handles csv files and extension case", {
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines("#%affymetrix-algorithm-param-apt-time-str=Thu Nov 26 10:23:45 2026", report_file)

  # csv file
  csv_file <- file.path(test_dir, "genotypes.csv")
  writeLines("a,b", csv_file)
  result <- rename_with_date_seq(report_file, csv_file)
  expect_equal(basename(result), "genotypes_261126_01.csv")

  # .TXT is counted with .txt, and the original case is kept
  writeLines("old", file.path(test_dir, "idecha_261126_01.TXT"))
  test_file <- file.path(test_dir, "idecha.txt")
  writeLines("new", test_file)
  result <- rename_with_date_seq(report_file, test_file)
  expect_equal(basename(result), "idecha_261126_02.txt")

  unlink(test_dir, recursive = TRUE)
})

test_that("rename_with_date_seq handles special characters in file names", {
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines("#%affymetrix-algorithm-param-apt-time-str=Thu Nov 26 10:23:45 2026", report_file)

  # Dots, brackets and spaces should not break the sequence pattern
  writeLines("old", file.path(test_dir, "my.ids (v1)_261126_01.txt"))
  test_file <- file.path(test_dir, "my.ids (v1).txt")
  writeLines("new", test_file)

  result <- rename_with_date_seq(report_file, test_file)
  expect_equal(basename(result), "my.ids (v1)_261126_02.txt")

  unlink(test_dir, recursive = TRUE)
})

test_that("rename_with_date_seq parses other date formats", {
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines("#%affymetrix-algorithm-param-apt-time-str=2026-11-26 10:23:45", report_file)

  test_file <- file.path(test_dir, "idecha.txt")
  writeLines("new", test_file)

  result <- rename_with_date_seq(report_file, test_file)
  expect_equal(basename(result), "idecha_261126_01.txt")

  unlink(test_dir, recursive = TRUE)
})

test_that("rename_with_date_seq does not rename without a valid date", {
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  test_file <- file.path(test_dir, "idecha.txt")
  writeLines("new", test_file)

  # No date line in report
  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines(c("cel_files\tcall_rate", "sample1.CEL\t99.1"), report_file)

  result <- rename_with_date_seq(report_file, test_file)
  expect_equal(result, test_file)
  expect_true(file.exists(test_file))

  # Date that cannot be parsed
  writeLines("#%affymetrix-algorithm-param-apt-time-str=not a date", report_file)

  result <- rename_with_date_seq(report_file, test_file)
  expect_equal(result, test_file)
  expect_true(file.exists(test_file))

  unlink(test_dir, recursive = TRUE)
})

test_that("rename_with_date_seq skips files already named with date and sequence", {
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines("#%affymetrix-algorithm-param-apt-time-str=Thu Nov 26 10:23:45 2026", report_file)

  test_file <- file.path(test_dir, "idecha_261126_03.txt")
  writeLines("old", test_file)

  result <- rename_with_date_seq(report_file, test_file)

  expect_equal(result, test_file)
  expect_true(file.exists(test_file))
  expect_length(list.files(test_dir, pattern = "^idecha"), 1)

  unlink(test_dir, recursive = TRUE)
})

test_that("rename_with_date_seq validates inputs correctly", {
  test_dir <- tempfile("rename_")
  dir.create(test_dir)

  report_file <- file.path(test_dir, "AxiomGT1.report.txt")
  writeLines("#%affymetrix-algorithm-param-apt-time-str=Thu Nov 26 10:23:45 2026", report_file)

  test_file <- file.path(test_dir, "idecha.txt")
  writeLines("new", test_file)

  xlsx_file <- file.path(test_dir, "data.xlsx")
  writeLines("x", xlsx_file)

  # Test non-existent files
  expect_error(
    rename_with_date_seq(file.path(test_dir, "missing.txt"), test_file),
    "Report file does not exist"
  )

  expect_error(
    rename_with_date_seq(report_file, file.path(test_dir, "missing.txt")),
    "File to rename does not exist"
  )

  # Test unsupported extension
  expect_error(
    rename_with_date_seq(report_file, xlsx_file),
    "Only .csv and .txt files are supported"
  )

  # Test invalid paths
  expect_error(
    rename_with_date_seq(report_file, c("a.txt", "b.txt")),
    "File path must be a single character string"
  )

  expect_error(
    rename_with_date_seq(NA_character_, test_file),
    "Report path must be a single character string"
  )

  unlink(test_dir, recursive = TRUE)
})
