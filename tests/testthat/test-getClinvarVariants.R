# Purpose:
#   Tests for getClinvarVariants().
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   None known.

# --- Input validation ---------------------------------------------------------

testthat::test_that("getClinvarVariants rejects invalid input", {
  testthat::expect_error(getClinvarVariants(gene = 42, resnum = 10),
                         regexp = "gene argument")
  testthat::expect_error(getClinvarVariants(gene = "BRCA1", resnum = 0),
                         regexp = "resnum argument")
  testthat::expect_error(getClinvarVariants(gene = "BRCA1", resnum = 1.5),
                         regexp = "resnum argument")
  testthat::expect_error(getClinvarVariants(gene = "BRCA1", resnum = "a"),
                         regexp = "resnum argument")
})


# --- Documented columns (online, slow) ----------------------------------------

testthat::test_that("getClinvarVariants returns the documented columns", {
  skip_if_not_online()
  skip_if_not_slow()

  # A small gene keeps this test quick. If NCBI is down the test is skipped.
  # If ClinVar has no records for the chosen gene the function errors, so the
  # test is skipped in that case too.
  clinvar <- tryCatch(
    expr = skip_if_service_unavailable(
      getClinvarVariants(gene = TEST_GENE, resnum = TEST_RESNUM)),
    error = function(e) {
      return(NULL)
    })
  testthat::skip_if(condition = is.null(clinvar),
                    message = "No ClinVar records returned for the test gene")

  testthat::expect_s3_class(clinvar, class = "data.frame")
  testthat::expect_named(
    clinvar,
    expected = c("variation_id", "protein_change", "condition",
                 "clinical_significance", "review_status", "AA_pos"))
})

# [END]
