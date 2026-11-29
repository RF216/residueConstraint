# Purpose:
#   Tests for fullStructuralConstraint().
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   None known.

# --- Input validation ---------------------------------------------------------

testthat::test_that("fullStructuralConstraint rejects invalid input", {
  testthat::expect_error(fullStructuralConstraint(gene = 1),
                         regexp = "gene argument")
  testthat::expect_error(
    fullStructuralConstraint(gene = TEST_GENE, chain = 2),
    regexp = "chain argument")
  testthat::expect_error(
    fullStructuralConstraint(gene = TEST_GENE, cutoff = c(8, 10)),
    regexp = "cutoff argument")
  testthat::expect_error(
    fullStructuralConstraint(gene = TEST_GENE, min_pLDDT = 150),
    regexp = "min_pLDDT argument")
})


# --- Toy protein (offline) ----------------------------------------------------

testthat::test_that("fullStructuralConstraint scores every confident residue", {
  skip_if_no_extdata()
  testthat::local_mocked_bindings(get_alphafold_pdb = mock_alphafold_pdb,
                                  get_gnomad_variants = mock_gnomad_variants,
                                  get_cds = mock_cds)

  results <- fullStructuralConstraint(gene = TOY_GENE)

  testthat::expect_s3_class(results, class = "data.frame")
  testthat::expect_named(results,
                         expected = c("resnum", "z", "p_value", "p_adj"))
  # Residue 5 has pLDDT 30 and is skipped
  testthat::expect_identical(results$resnum, expected = 1:4)
  testthat::expect_true(
    all(results$p_adj >= (results$p_value - 1e-12), na.rm = TRUE))
})


# --- Real protein (online, slow) ----------------------------------------------

testthat::test_that("fullStructuralConstraint works on a real protein", {
  skip_if_not_online()
  skip_if_not_slow()

  results <- skip_if_service_unavailable(
    fullStructuralConstraint(gene = TEST_GENE))

  testthat::expect_s3_class(results, class = "data.frame")
  testthat::expect_named(results,
                         expected = c("resnum", "z", "p_value", "p_adj"))
  testthat::expect_gt(nrow(results), expected = 50)
})

# [END]
