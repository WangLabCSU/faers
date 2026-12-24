testthat::test_that("Parsing FAERS ascii data works well", {
    data <- faers_parse(
        internal_file("extdata", "aers_ascii_2004q1.zip"),
        compress_dir = tempdir()
    )
    testthat::expect_s4_class(data, "FAERSascii")
    testthat::expect_null(data@meddra)
    testthat::expect_false(data@deduplication)
    testthat::expect_false(data@standardization)
    testthat::expect_equal(data@format, "ascii")

    testthat::expect_false(anyNA(data@data$demo$primaryid))
    testthat::expect_false(anyNA(data@data$drug$primaryid))
    testthat::expect_false(anyNA(data@data$indi$primaryid))
    testthat::expect_false(anyNA(data@data$reac$primaryid))
    testthat::expect_false(anyNA(data@data$ther$primaryid))
    testthat::expect_false(anyNA(data@data$rpsr$primaryid))
    testthat::expect_false(anyNA(data@data$outc$primaryid))

    data2 <- faers_parse(internal_file("extdata", "aers_ascii_2004q1.zip"),
        compress_dir = tempdir()
    )
    testthat::expect_s4_class(data2, "FAERSascii")
    testthat::expect_null(data2@meddra)
    testthat::expect_false(data2@deduplication)
    testthat::expect_false(data2@standardization)
    testthat::expect_equal(data2@format, "ascii")
})

testthat::test_that("Age in decades is correctly converted to years", {
    data <- faers_parse(
        internal_file("extdata", "faers_ascii_2017q2.zip"),
        compress_dir = tempdir()
    )
    demo <- data@data$demo
    testthat::expect_equal(demo[age_cod == "DEC", age], 8)
    testthat::expect_equal(demo[age_cod == "DEC", age_in_years], 80)
})

testthat::test_that("ASCII parsing escapes invalid UTF-8 bytes before unification (#24)", {
    path <- tempfile("faers_ascii_2017q2_")
    utils::unzip(internal_file("extdata", "faers_ascii_2017q2.zip"), exdir = path)
    rows <- paste0(
        "primaryid$caseid$drug_seq$lot_num$nda_num\n",
        "165897511$16589751$1$33298?\xad1B$103950\n",
        "165897511$16589751$2$caf\xc3\xa9$103950\n",
        "165897511$16589751$3$$103950\n"
    )
    writeBin(charToRaw(rows), file.path(path, "ascii", "DRUG17Q2.txt"))
    drug <- faers_parse(path)@data$drug
    testthat::expect_true(all(validUTF8(drug$lot_num)))
    testthat::expect_identical(drug$lot_num[1], "33298?<ad>1B")
    testthat::expect_identical(nchar(drug$lot_num[1], type = "width"), 12L)
    testthat::expect_identical(charToRaw(drug$lot_num[2]), charToRaw("caf\xc3\xa9"))
    testthat::expect_true(is.na(drug$lot_num[3]))
})
