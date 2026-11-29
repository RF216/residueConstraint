# Purpose:
#   Tests for residueConstraintSignificance().
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   None known.

# --- Input validation ---------------------------------------------------------

testthat::test_that("residueConstraintSignificance rejects invalid input", {
  testthat::expect_error(
    residueConstraintSignificance(gene = "", resnum = TEST_RESNUM),
    regexp = "gene argument")
  testthat::expect_error(
    residueConstraintSignificance(gene = TEST_GENE, resnum = NA),
    regexp = "resnum argument")
  testthat::expect_error(
    residueConstraintSignificance(gene = TEST_GENE, resnum = TEST_RESNUM,
                                  cutoff = "8"),
    regexp = "cutoff argument")
})


# --- Toy protein (offline) ----------------------------------------------------

testthat::test_that("residueConstraintSignificance returns a p-value (toy)", {
  skip_if_no_extdata()
  testthat::local_mocked_bindings(get_alphafold_pdb = mock_alphafold_pdb,
                                  get_gnomad_variants = mock_gnomad_variants,
                                  get_cds = mock_cds)

  p_value <- residueConstraintSignificance(gene = TOY_GENE, resnum = 2)

  testthat::expect_type(p_value, type = "double")
  testthat::expect_length(p_value, n = 1)
  testthat::expect_gte(p_value, expected = 0)
  testthat::expect_lte(p_value, expected = 1)
})


# --- Real residue (online, slow) ----------------------------------------------

testthat::test_that("residueConstraintSignificance returns a p-value", {
  skip_if_not_online()
  skip_if_not_slow()

  p_value <- skip_if_service_unavailable(
    residueConstraintSignificance(gene = TEST_GENE, resnum = TEST_RESNUM))

  testthat::expect_gte(p_value, expected = 0)
  testthat::expect_lte(p_value, expected = 1)
})

# [END]
