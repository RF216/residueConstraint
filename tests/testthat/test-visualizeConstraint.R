# Purpose:
#   Tests for visualizeConstraint().
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   None known.

# --- Input validation ---------------------------------------------------------

testthat::test_that("visualizeConstraint rejects invalid input", {
  testthat::skip_if_not_installed(pkg = "r3dmol")

  valid_results <- data.frame(resnum = 1:3, z = c(-2, 0, 2))

  testthat::expect_error(
    visualizeConstraint(gene = 1, results = valid_results),
    regexp = "gene argument")
  testthat::expect_error(
    visualizeConstraint(gene = TEST_GENE, results = "not a data frame"),
    regexp = "results argument")
  testthat::expect_error(
    visualizeConstraint(gene = TEST_GENE,
                        results = data.frame(resnum = 1:3)),
    regexp = "results argument")
  testthat::expect_error(
    visualizeConstraint(gene = TEST_GENE, results = valid_results,
                        z_limit = -1),
    regexp = "z_limit argument")
})


# --- Widget output (online) ---------------------------------------------------

testthat::test_that("visualizeConstraint returns an r3dmol widget", {
  testthat::skip_if_not_installed(pkg = "r3dmol")
  skip_if_not_online()

  constraint_results <- data.frame(resnum = 1:20,
                                   z = seq(from = -3, to = 3,
                                           length.out = 20))
  widget <- skip_if_service_unavailable(
    visualizeConstraint(gene = TEST_GENE, results = constraint_results))

  testthat::expect_s3_class(widget, class = "r3dmol")
})

# [END]
