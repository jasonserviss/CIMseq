
test_that("check the CIMseqData show function", {
  expect_silent(CIMseqSinglets_test)
})

test_that("check the CIMseqSwarm show function", {
  expect_silent(CIMseqSwarm_test)
})

test_that("check that the .showCIMseqData function outputs the expected result", {
  out_sng <- testthat::capture_output(.showCIMseqData(CIMseqSinglets_test))
  
  expect_match(out_sng, "Class: CIMseqSinglets")
  expect_match(out_sng, "1\\. counts\\n<2000 elements><79 columns>")
  expect_match(out_sng, "2\\. counts\\.log")
  expect_match(out_sng, "3\\. counts\\.cpm")
  expect_match(out_sng, "4\\. counts\\.ercc\\n<92 elements><79 columns>")
  expect_match(out_sng, "5\\. dim\\.red\\n<79 elements><2 columns>")
  expect_match(out_sng, "6\\. classification\\nHOS HCT116 HOS\\.\\.\\.\\n<74 more elements>")
  expect_match(out_sng, "7\\. norm\\.to\\n1e\\+06")
  
  out_mul <- testthat::capture_output(.showCIMseqData(CIMseqMultiplets_test))
  
  expect_match(out_mul, "Class: CIMseqMultiplets")
  expect_match(out_mul, "1\\. counts\\n<2000 elements><3 columns>")
  expect_match(out_mul, "4\\. counts\\.ercc\\n<92 elements><3 columns>")
  expect_match(out_mul, "5\\. features")
  expect_match(out_mul, "6\\. norm\\.to\\n1e\\+06")
  
  expect_error(invisible(capture.output(.showCIMseqData("a"))))
})

test_that("check that the .showCIMseqSwarm function outputs the expected result", {
  output <- testthat::capture_output(.showCIMseqSwarm(CIMseqSwarm_test))
  
  expect_match(output, "Class: CIMseqSwarm")
  expect_match(output, "1\\. fractions")
  expect_match(output, "2\\. costs")
  expect_match(output, "3\\. convergence")
  expect_match(output, "4\\. stats")
  expect_match(output, "5\\. singlet\\.idx")
  expect_match(output, "6\\. arguments")
  expect_match(output, "7\\. cells\\.per\\.multiplet")
  expect_match(output, "List of length 400")
})

test_that("check that the .showBasics function outputs the expected result", {
  output1 <- testthat::capture_output(.showBasics(LETTERS[1:3]))
  output2 <- testthat::capture_output(.showBasics(LETTERS[1:6]))
  
  expected1 <- "A B C\n-----------\n"
  expected2 <- "A B C...\n<1 more elements>\n-----------\n"
  
  expect_identical(output1, expected1)
  expect_identical(output2, expected2)
  expect_identical(.showBasics(call("round", 10.5)), "")
})

test_that("check that the .showList function outputs the expected result", {
  output <- testthat::capture_output(.showList(list(a = 1:5)))
  expected <- "[1] \"List of length 1\"\n-----------\n"
  expect_identical(output, expected)
})

test_that("check that the .showMatrix function outputs the expected result", {
  output <- testthat::capture_output(.showMatrix(matrix(c(1:10), ncol = 2)))
  expected <- paste0(
    "<5 elements><2 columns>\n     [,1] [,2]\n[1,]    1    6\n[2,]    2    7",
    "\n[3,]    3    8\n\n-----------\n"
  )
  expect_identical(output, expected)
  
  #NA matrix
  output <- testthat::capture_output(.showMatrix(matrix(NA)))
  expect_identical(output, '[1] \"NA\"\n\n-----------\n')
})


