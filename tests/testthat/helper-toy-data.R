# Purpose:
#   Helper objects shared by all test files (sourced automatically by
#   testthat). They build a tiny, fully offline "protein" so the logic can be
#   tested without downloading anything.
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   None known.
#
# Toy structure: 5 residues on a straight line, C-beta atoms 5 angstroms apart
#   residue : 1    2    3    4    5
#   name    : ALA  LEU  GLY  SER  VAL
#   x (A)   : 0    5    10   15   20
#   pLDDT   : 90   90   90   90   30     (residue 5 is low confidence)
# Glycine (residue 3) has no CB, so its CA sits at the "CB" position.

# --- Global constants ---------------------------------------------------------

# Genes used by the input-validation, mocked and online tests
TEST_GENE <- "UBD"
TOY_GENE <- "TOY"

# Residue used by the input-validation and online tests
TEST_RESNUM <- 25L

# Error messages that mean a web service is down or unreachable (HTTP 429 and
# 5xx, DNS and connection failures, timeouts, failed downloads). A test that
# hits one of these is skipped; any other error is still reported.
SERVICE_DOWN_PATTERN <- paste(
  c("HTTP[^0-9]{0,20}(429|5[0-9]{2})",
    "Service Unavailable", "Bad Gateway", "Gateway Time-?out",
    "Too Many Requests", "Could not resolve host", "Could not download",
    "Couldn't connect", "Failed to connect", "Timeout was reached",
    "timed out", "Connection (reset|refused)", "SSL connect error"),
  collapse = "|")


# --- Toy structure ------------------------------------------------------------

#' Build the toy atom table (CA and CB atoms of the 5 toy residues)
#'
#' @return A data frame with the columns of a PDB atom table.
make_toy_atoms <- function() {
  residues <- data.frame(resno = 1:5,
                         resid = c("ALA", "LEU", "GLY", "SER", "VAL"),
                         x = c(0, 5, 10, 15, 20),
                         b = c(90, 90, 90, 90, 30),
                         stringsAsFactors = FALSE)

  # One atom type for every residue, shifted along x
  build_atoms <- function(elety, shift) {
    atom_table <- data.frame(type = "ATOM",
                             elety = elety,
                             alt = NA_character_,
                             resid = residues$resid,
                             chain = "A",
                             resno = residues$resno,
                             insert = NA_character_,
                             x = (residues$x + shift),
                             y = 0,
                             z = 0,
                             b = residues$b,
                             stringsAsFactors = FALSE)
    return(atom_table)
  }

  ca_atoms <- build_atoms(elety = "CA", shift = -1.5)
  # Glycine has no CB, so its CA sits at the "CB" position
  is_glycine <- (ca_atoms$resid == "GLY")
  ca_atoms$x[is_glycine] <- residues$x[residues$resid == "GLY"]

  cb_atoms <- build_atoms(elety = "CB", shift = 0)
  cb_atoms <- cb_atoms[cb_atoms$resid != "GLY", ]

  atom_table <- rbind(ca_atoms, cb_atoms)
  atom_table <- atom_table[order(atom_table$resno, atom_table$elety), ]
  rownames(atom_table) <- NULL

  return(atom_table)
}

#' What get_alphafold_pdb() would return (only the $atom slot is used)
#'
#' @return A list with one element, `atom` (the toy atom table).
toy_protein <- function() {
  return(list(atom = make_toy_atoms()))
}


# --- Toy variants and CDS -----------------------------------------------------

#' Build a gnomAD-like variant table
#'
#' Missense at residues 1, 2, 2, 1 (duplicate id), 4 and NA; synonymous at
#' residue 3.
#'
#' @return A data frame with `variant_id`, `consequence` and `aa_pos`.
make_toy_vars <- function() {
  toy_vars <- data.frame(
    variant_id = c("v1", "v2", "v3", "v1", "v4", "v5", "v6"),
    consequence = c(rep("missense_variant", 4),
                    "missense_variant",
                    "synonymous_variant",
                    "missense_variant"),
    aa_pos = c(1L, 2L, 2L, 1L, 4L, 3L, NA),
    stringsAsFactors = FALSE)

  return(toy_vars)
}

#' Build a random but valid CDS: ATG + random sense codons + TAA
#'
#' @param n_codons Number of codons.
#' @param seed RNG seed, so that the CDS is reproducible.
#' @return A character string holding the CDS.
make_toy_cds <- function(n_codons = 300, seed = 42) {
  bases <- c("A", "C", "G", "T")
  codons <- as.vector(outer(X = bases,
                            Y = outer(X = bases, Y = bases, FUN = paste0),
                            FUN = paste0))
  codons <- setdiff(x = codons, y = c("ATG", "TAA", "TAG", "TGA"))

  set.seed(seed)
  middle_codons <- sample(x = codons, size = (n_codons - 2), replace = TRUE)
  cds <- paste0("ATG", paste(middle_codons, collapse = ""), "TAA")

  return(cds)
}


# --- Mocks for the online functions -------------------------------------------
# Their signatures mirror the package functions they replace.

mock_alphafold_pdb <- function(gene, taxon = 9606) {
  return(toy_protein())
}

mock_gnomad_variants <- function(gene) {
  return(make_toy_vars())
}

mock_cds <- function(gene, pdb, chain = "A") {
  return(make_toy_cds())
}


# --- Skip helpers -------------------------------------------------------------

#' Tests that need the shipped CSV tables are skipped if the files are missing
#'
#' @return Invisible NULL (called for its side effect of skipping a test).
skip_if_no_extdata <- function() {
  has_codon_table <- nzchar(system.file("extdata", "codon_table.csv",
                                        package = "residueConstraint"))
  has_mutation_rates <- nzchar(system.file("extdata", "mutation_rates.csv",
                                           package = "residueConstraint"))
  have_files <- (has_codon_table && has_mutation_rates)

  testthat::skip_if_not(
    condition = have_files,
    message = "codon_table.csv / mutation_rates.csv not found in inst/extdata")

  return(invisible(NULL))
}

#' Slow online tests only run when RUN_SLOW_TESTS=true
#'
#' @return Invisible NULL (called for its side effect of skipping a test).
skip_if_not_slow <- function() {
  run_slow <- identical(x = Sys.getenv("RUN_SLOW_TESTS"), y = "true")

  testthat::skip_if_not(
    condition = run_slow,
    message = "Set RUN_SLOW_TESTS=true to run slow online tests")

  return(invisible(NULL))
}

#' Online tests are skipped on CRAN or when there is no internet connection
#'
#' @return Invisible NULL (called for its side effect of skipping a test).
skip_if_not_online <- function() {
  testthat::skip_on_cran()
  testthat::skip_if_offline(host = "r-project.org")

  return(invisible(NULL))
}

#' Run an online call, skipping the test if the web service is unavailable
#'
#' Only outages (see SERVICE_DOWN_PATTERN) skip the test. Any other error is
#' raised again, so real bugs are still reported.
#'
#' @param expr The online call to run (evaluated lazily).
#' @return The value of `expr`.
skip_if_service_unavailable <- function(expr) {
  result <- tryCatch(
    expr = expr,
    error = function(e) {
      error_message <- conditionMessage(e)

      if (grepl(pattern = SERVICE_DOWN_PATTERN, x = error_message,
                ignore.case = TRUE)) {
        first_line <- strsplit(x = error_message, split = "\n",
                               fixed = TRUE)[[1]][1]
        testthat::skip(message = paste("Web service unavailable:",
                                       first_line))
      } else {
        stop(e)
      }
    })

  return(result)
}

# [END]
