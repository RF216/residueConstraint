# Purpose:
#   Tests for residueConstraint().
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   None known.

# --- Input validation ---------------------------------------------------------

testthat::test_that("residueConstraint rejects invalid input", {
  testthat::expect_error(
    residueConstraint(gene = NA_character_, resnum = TEST_RESNUM),
    regexp = "gene argument")
  testthat::expect_error(residueConstraint(gene = TEST_GENE, resnum = 0),
                         regexp = "resnum argument")
  testthat::expect_error(
    residueConstraint(gene = TEST_GENE, resnum = TEST_RESNUM, chain = NULL),
    regexp = "chain argument")
  testthat::expect_error(
    residueConstraint(gene = TEST_GENE, resnum = TEST_RESNUM, cutoff = -1),
    regexp = "cutoff argument")
  testthat::expect_error(
    residueConstraint(gene = TEST_GENE, resnum = TEST_RESNUM,
                      min_pLDDT = -5),
    regexp = "min_pLDDT argument")
})


# --- Toy protein (offline) ----------------------------------------------------

testthat::test_that("residueConstraint returns a single z-score (toy)", {
  skip_if_no_extdata()
  testthat::local_mocked_bindings(get_alphafold_pdb = mock_alphafold_pdb,
                                  get_gnomad_variants = mock_gnomad_variants,
                                  get_cds = mock_cds)

  set.seed(1)
  z_score <- residueConstraint(gene = TOY_GENE, resnum = 2)

  testthat::expect_type(z_score, type = "double")
  testthat::expect_length(z_score, n = 1)
})


# --- Real residue (online, slow) ----------------------------------------------

testthat::test_that("residueConstraint returns a finite z-score", {
  skip_if_not_online()
  skip_if_not_slow()

  z_score <- skip_if_service_unavailable(
    residueConstraint(gene = TEST_GENE, resnum = TEST_RESNUM))

  testthat::expect_type(z_score, type = "double")
  testthat::expect_length(z_score, n = 1)
  testthat::expect_true(is.finite(z_score))
})

# [END]
