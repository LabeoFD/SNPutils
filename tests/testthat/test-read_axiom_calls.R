test_that("read_axiom_calls skips header lines and reads genotypes", {
  # Create test calls file
  test_content <- c(
    "#%affymetrix-algorithm-param-apt-time-str=Thu Nov 26 10:23:45 2026",
    "#%other-header-info",
    "#%chip_type=Axiom_Genofil2",
    "probeset_id\t1234567890123456789012_A01_S1.CEL\t1234567890123456789012_A03_S2.CEL",
    "AX-1\t0\t1",
    "AX-2\t2\t-1",
    "AX-3\t1\t1"
  )
  
  test_file <- tempfile(fileext = ".txt")
  writeLines(test_content, test_file)
  
  result <- read_axiom_calls(test_file)
  
  # Test structure
  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 3)
  expect_equal(names(result), c("probeset_id",
                                "1234567890123456789012_A01_S1.CEL",
                                "1234567890123456789012_A03_S2.CEL"))
  
  # Test values
  expect_equal(result$probeset_id, c("AX-1", "AX-2", "AX-3"))
  expect_equal(result[[3]], c(1, -1, 1))
  
  # Clean up
  unlink(test_file)
})

test_that("read_axiom_calls handles long headers", {
  # More than 1000 header lines
  test_content <- c(
    paste0("#%header-line-", 1:1500),
    "probeset_id\tS1.CEL",
    "AX-1\t2"
  )
  
  test_file <- tempfile(fileext = ".txt")
  writeLines(test_content, test_file)
  
  result <- read_axiom_calls(test_file)
  
  expect_equal(nrow(result), 1)
  expect_equal(names(result), c("probeset_id", "S1.CEL"))
  
  unlink(test_file)
})

test_that("read_axiom_calls cleans column names", {
  # Byte order mark and stray spaces in column names
  test_content <- c(
    "#%header",
    "\ufeffprobeset_id\t S1.CEL ",
    "AX-1\t0"
  )
  
  test_file <- tempfile(fileext = ".txt")
  writeLines(test_content, test_file, useBytes = TRUE)
  
  result <- read_axiom_calls(test_file)
  
  expect_equal(names(result), c("probeset_id", "S1.CEL"))
  
  unlink(test_file)
})

test_that("read_axiom_calls validates inputs correctly", {
  # Test non-existent file
  expect_error(
    read_axiom_calls("nonexistent_file.txt"),
    "Calls file does not exist"
  )
  
  # Test invalid path
  expect_error(
    read_axiom_calls(c("a.txt", "b.txt")),
    "Calls file must be a single character string"
  )
  
  # Test header only
  test_file <- tempfile(fileext = ".txt")
  writeLines(c("#%header", "#%other"), test_file)
  
  expect_error(
    read_axiom_calls(test_file),
    "No data found in calls file"
  )
  
  # Test missing probeset_id column
  writeLines(c("#%header", "id\tS1.CEL", "AX-1\t0"), test_file)
  
  expect_error(
    read_axiom_calls(test_file),
    "Missing column: probeset_id"
  )
  
  unlink(test_file)
})
