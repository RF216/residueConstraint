# Purpose:
#   Tests for the internal helpers in R/helpers.R. testthat runs inside the
#   package namespace, so internal functions are visible.
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   None known.

# --- Input validation ---------------------------------------------------------

testthat::test_that("check_gene accepts one string and rejects the rest", {
  testthat::expect_true(check_gene(TEST_GENE))
  testthat::expect_error(check_gene(NULL), regexp = "gene argument")
  testthat::expect_error(check_gene(NA_character_), regexp = "gene argument")
  testthat::expect_error(check_gene(""), regexp = "gene argument")
  testthat::expect_error(check_gene(c("A", "B")), regexp = "gene argument")
})

testthat::test_that("check_residue_args skips resnum when NULL", {
  testthat::expect_true(check_residue_args(TEST_GENE, NULL, "A", 8, 50))
  testthat::expect_error(check_residue_args(TEST_GENE, 0, "A", 8, 50),
                         regexp = "resnum argument")
})


# --- Structure and contact sets -----------------------------------------------

testthat::test_that("cb_distance_matrix is symmetric and applies pLDDT", {
  atoms <- make_toy_atoms()

  dist_matrix <- cb_distance_matrix(atoms, min_plddt = 50)
  # Residue 5 (pLDDT 30) is dropped
  testthat::expect_equal(dim(dist_matrix), expected = c(4, 4))
  testthat::expect_identical(
    rownames(dist_matrix),
    expected = c("A:ALA1", "A:LEU2", "A:GLY3", "A:SER4"))
  testthat::expect_equal(dist_matrix, expected = t(dist_matrix))
  testthat::expect_equal(unname(diag(dist_matrix)),
                         expected = rep(x = 0, times = 4))
  testthat::expect_equal(dist_matrix["A:ALA1", "A:LEU2"], expected = 5)
  testthat::expect_equal(dist_matrix["A:ALA1", "A:SER4"], expected = 15)

  # Glycine uses its CA atom, so all 5 residues are kept without the filter
  dist_matrix_all <- cb_distance_matrix(atoms, min_plddt = 0)
  testthat::expect_equal(dim(dist_matrix_all), expected = c(5, 5))
})

testthat::test_that("contact_set returns residues within the cutoff", {
  atoms <- make_toy_atoms()
  dist_matrix <- cb_distance_matrix(atoms, min_plddt = 50)

  contacts <- contact_set(dist_matrix, atoms, resno = 2, chain = "A",
                          cutoff = 8, min_plddt = 50)

  testthat::expect_s3_class(contacts, class = "data.frame")
  testthat::expect_named(contacts,
                         expected = c("chain", "resid", "resno", "dist_A"))
  testthat::expect_identical(contacts$resno, expected = 1:3)
  testthat::expect_identical(contacts$resid,
                             expected = c("ALA", "LEU", "GLY"))
  testthat::expect_equal(contacts$dist_A, expected = c(5, 0, 5))
})

testthat::test_that("contact_set gives informative errors", {
  atoms <- make_toy_atoms()
  dist_matrix <- cb_distance_matrix(atoms, min_plddt = 50)

  testthat::expect_error(contact_set(dist_matrix, atoms, 99, "A", 8, 50),
                         regexp = "missing")
  testthat::expect_error(contact_set(dist_matrix, atoms, 5, "A", 8, 50),
                         regexp = "pLDDT")
})

testthat::test_that("pdb_sequence returns one-letter codes in order", {
  seq_table <- pdb_sequence(toy_protein(), chain = "A")

  testthat::expect_s3_class(seq_table, class = "data.frame")
  testthat::expect_identical(seq_table$resno, expected = 1:5)
  testthat::expect_identical(seq_table$aa_code,
                             expected = c("A", "L", "G", "S", "V"))
})


# --- Observed variation -------------------------------------------------------

testthat::test_that("observed_missense_count counts unique missense variants", {
  contacts <- data.frame(resno = 1:3)
  toy_vars <- make_toy_vars()

  # v1 (duplicated row, counted once), v2, v3; v4 is outside the contact set
  # and v6 has no position
  testthat::expect_equal(observed_missense_count(contacts, toy_vars),
                         expected = 3)
  testthat::expect_equal(
    observed_missense_count(data.frame(resno = 4), toy_vars),
    expected = 1)
  testthat::expect_equal(
    observed_missense_count(data.frame(resno = 50), toy_vars),
    expected = 0)
})

testthat::test_that("observed_synonymous_count counts unique synonymous", {
  toy_vars <- make_toy_vars()

  testthat::expect_equal(
    observed_synonymous_count(data.frame(resno = 1:3), toy_vars),
    expected = 1)
  testthat::expect_equal(
    observed_synonymous_count(data.frame(resno = 1:2), toy_vars),
    expected = 0)
})


# --- Expected variation: CDS checks -------------------------------------------

testthat::test_that("check_cds flags length and stop-codon problems", {
  # 8 bases: not divisible by 3 and no stop codon. This check does not need
  # the codon table.
  invalid_cds <- check_cds("ATGGCCTA")

  testthat::expect_s3_class(invalid_cds, class = "data.frame")
  testthat::expect_false(invalid_cds$div_by_three)
  testthat::expect_true(invalid_cds$starts_atg)
  testthat::expect_false(invalid_cds$ends_stop)
  testthat::expect_false(invalid_cds$no_internal_stop)
})

testthat::test_that("translate_cds and check_cds accept a valid CDS", {
  skip_if_no_extdata()

  testthat::expect_identical(translate_cds("ATGGCCTAA"), expected = "MA*")
  testthat::expect_identical(translate_cds("ATGNNNTAA"), expected = "MX*")

  valid_cds <- check_cds("ATGGCCTAA")
  testthat::expect_true(all(unlist(valid_cds)))
  testthat::expect_false(check_cds("ATGTAAGCCTAA")$no_internal_stop)
  testthat::expect_false(check_cds("ATGNCCTAA")$no_ambiguous_bases)
})


# --- Expected variation: mutation model ---------------------------------------

testthat::test_that("codon_mutability returns per-codon mutabilities", {
  skip_if_no_extdata()
  cds <- make_toy_cds(n_codons = 60)

  mutability <- codon_mutability(cds)

  testthat::expect_named(mutability,
                         expected = c("codons", "synonymous", "missense"))
  testthat::expect_equal(nrow(mutability$codons), expected = 60)
  testthat::expect_named(
    mutability$codons,
    expected = c("codon_index", "codon", "aa", "syn_mut", "mis_mut",
                 "nonsense_mut"))
  testthat::expect_true(all(mutability$codons$syn_mut >= 0))
  testthat::expect_equal(sum(mutability$codons$syn_mut),
                         expected = mutability$synonymous)
  testthat::expect_equal(sum(mutability$codons$mis_mut),
                         expected = mutability$missense)
})

testthat::test_that("constraint_score returns documented elements", {
  skip_if_no_extdata()
  cds <- make_toy_cds()
  contacts <- data.frame(resno = 1:10)

  first_score <- constraint_score(cds, contacts, obs_missense = 0,
                                  n_perm = 200, batch = 100, seed = 1)
  second_score <- constraint_score(cds, contacts, obs_missense = 0,
                                   n_perm = 200, batch = 100, seed = 1)

  testthat::expect_named(
    first_score,
    expected = c("t_e", "n_residues", "m_o", "m_e", "m_sigma", "z"))
  # The same seed must give the same result
  testthat::expect_identical(first_score, expected = second_score)
  testthat::expect_equal(first_score$n_residues, expected = 10)
  testthat::expect_gte(first_score$m_e, expected = 0)
  testthat::expect_lte(first_score$m_e,
                       expected = max(0, round(first_score$t_e)))
})

testthat::test_that("constraint_pvalues returns valid probabilities", {
  skip_if_no_extdata()
  cds <- make_toy_cds()
  contacts <- data.frame(resno = 1:10)

  low <- constraint_pvalues(cds, contacts, obs_missense = 0,
                            n_perm = 500, seed = 1)
  high <- constraint_pvalues(cds, contacts, obs_missense = 1e9,
                             n_perm = 500, seed = 1)

  testthat::expect_true(
    all(c("p_binom", "p_emp", "p_norm") %in% names(low)))
  testthat::expect_gte(low$p_binom, expected = 0)
  testthat::expect_lte(low$p_binom, expected = 1)
  # Fewer observed variants gives a smaller p-value
  testthat::expect_lte(low$p_binom, expected = high$p_binom)
  testthat::expect_equal(high$p_binom, expected = 1)
})

testthat::test_that("constraint_score warns about residues beyond the CDS", {
  skip_if_no_extdata()
  cds <- make_toy_cds(n_codons = 50)

  testthat::expect_warning(
    constraint_score(cds, data.frame(resno = c(1, 500)), obs_missense = 0,
                     n_perm = 50, batch = 50, seed = 1),
    regexp = "not found")
})


# --- Online helpers -----------------------------------------------------------

testthat::test_that("online helpers return the expected structure", {
  skip_if_not_online()

  # Each call is skipped (not failed) if its web service is down
  protein <- skip_if_service_unavailable(get_alphafold_pdb(TEST_GENE))
  testthat::expect_s3_class(protein, class = "pdb")
  testthat::expect_gt(nrow(protein$atom), expected = 0)

  mane_id <- skip_if_service_unavailable(get_mane_select(TEST_GENE))
  testthat::expect_match(mane_id, regexp = "^ENST")

  gnomad_vars <- skip_if_service_unavailable(get_gnomad_variants(TEST_GENE))
  testthat::expect_s3_class(gnomad_vars, class = "data.frame")
  testthat::expect_true(
    all(c("variant_id", "consequence", "aa_pos") %in% names(gnomad_vars)))
})

# [END]
