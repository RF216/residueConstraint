# Purpose:
#   Tests for contactSet().
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   None known.

# --- Input validation ---------------------------------------------------------

testthat::test_that("contactSet rejects invalid input", {
  # gene must be a single non-missing string
  testthat::expect_error(contactSet(gene = 123, resnum = TEST_RESNUM),
                         regexp = "gene argument")
  testthat::expect_error(
    contactSet(gene = c("UBD", "TP53"), resnum = TEST_RESNUM),
    regexp = "gene argument")

  # resnum must be a single positive whole number
  testthat::expect_error(contactSet(gene = TEST_GENE, resnum = -3),
                         regexp = "resnum argument")
  testthat::expect_error(contactSet(gene = TEST_GENE, resnum = 2.5),
                         regexp = "resnum argument")
  testthat::expect_error(contactSet(gene = TEST_GENE, resnum = "a"),
                         regexp = "resnum argument")

  # chain, cutoff and min_pLDDT have their own checks
  testthat::expect_error(
    contactSet(gene = TEST_GENE, resnum = TEST_RESNUM, chain = 1),
    regexp = "chain argument")
  testthat::expect_error(
    contactSet(gene = TEST_GENE, resnum = TEST_RESNUM, cutoff = 0),
    regexp = "cutoff argument")
  testthat::expect_error(
    contactSet(gene = TEST_GENE, resnum = TEST_RESNUM, min_pLDDT = 101),
    regexp = "min_pLDDT argument")
})


# --- Toy structure (offline) --------------------------------------------------

testthat::test_that("contactSet returns the expected contacts (toy)", {
  testthat::local_mocked_bindings(get_alphafold_pdb = mock_alphafold_pdb)

  contacts <- contactSet(gene = TOY_GENE, resnum = 2)

  testthat::expect_s3_class(contacts, class = "data.frame")
  testthat::expect_named(contacts,
                         expected = c("chain", "resid", "resno", "dist_A"))
  # Residue 4 is 10 A away, so it is outside the default cutoff
  testthat::expect_identical(contacts$resno, expected = 1:3)
  testthat::expect_equal(contacts$dist_A, expected = c(5, 0, 5))
  testthat::expect_true(all(contacts$chain == "A"))
})

testthat::test_that("contactSet cutoff changes the contact set size (toy)", {
  testthat::local_mocked_bindings(get_alphafold_pdb = mock_alphafold_pdb)

  tight <- contactSet(gene = TOY_GENE, resnum = 2, cutoff = 3)
  wide <- contactSet(gene = TOY_GENE, resnum = 2, cutoff = 12)

  # The tight cutoff keeps only the residue itself
  testthat::expect_identical(tight$resno, expected = 2L)
  testthat::expect_gt(nrow(wide), expected = nrow(tight))
})

testthat::test_that("contactSet errors on missing or low-confidence residues", {
  testthat::local_mocked_bindings(get_alphafold_pdb = mock_alphafold_pdb)

  testthat::expect_error(contactSet(gene = TOY_GENE, resnum = 99),
                         regexp = "missing")
  # Residue 5 has pLDDT 30, below the default minimum of 50
  testthat::expect_error(contactSet(gene = TOY_GENE, resnum = 5),
                         regexp = "pLDDT")
})


# --- Real structure (online) --------------------------------------------------

testthat::test_that("contactSet works on a real structure", {
  skip_if_not_online()

  contacts <- skip_if_service_unavailable(
    contactSet(gene = TEST_GENE, resnum = TEST_RESNUM))

  testthat::expect_s3_class(contacts, class = "data.frame")
  testthat::expect_true(TEST_RESNUM %in% contacts$resno)
  testthat::expect_equal(contacts$dist_A[contacts$resno == TEST_RESNUM],
                         expected = 0)
  testthat::expect_true(all(contacts$dist_A < 8))
})

# [END]
