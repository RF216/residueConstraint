# Purpose:
#   Exported function contactSet(): find the residues in
#   structural contact with a residue of interest.
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   None known.

#' Calculates the Structural Contact Set of a Residue
#'
#' A function that finds all residues whose C-beta atom (C-alpha for glycine)
#' lies within a distance cutoff of a residue of interest in the AlphaFold
#' structure of a human protein. The contact set is the unit over which
#' missense constraint is evaluated by \code{\link{residueConstraint}}.
#'
#' @param gene A character string giving the HGNC gene symbol of a human gene
#' (e.g., "UBD").
#' @param resnum A positive integer indicating the residue (amino-acid position)
#' of interest, numbered as in the AlphaFold structure.
#' @param chain A character string indicating the chain of the structure to use.
#' Default value is "A".
#' @param cutoff A positive number indicating the C-beta distance cutoff, in
#' angstroms, used to define a contact. Default value is 8.
#' @param min_pLDDT A number between 0 and 100 indicating the minimum AlphaFold
#' pLDDT confidence for a residue to be included. Default value is 50.
#'
#' @return Returns a data frame with one row per residue in contact (including
#' the residue of interest itself).
#' \itemize{
#'   \item chain - A value of class "character" indicating the chain.
#'   \item resid - A value of class "character" indicating the three-letter
#'   residue name.
#'   \item resno - A value of class "integer" indicating the residue number.
#'   \item dist_A - A value of class "numeric" indicating the C-beta distance,
#'   in angstroms, to the residue of interest.
#' }
#'
#' @examples
#' # Note: examples that query UniProt, AlphaFold, gnomAD, Ensembl or ClinVar
#' # require an internet connection and are therefore wrapped in \dontrun{}.
#' # Example 1:
#' # Contact set of residue 25 of FAT10 (gene UBD) using default settings
#' \dontrun{
#' contacts <- contactSet(gene = "UBD", resnum = 25)
#' head(contacts)
#' nrow(contacts) # number of residues in contact
#' }
#'
#' # Example 2:
#' # A stricter distance cutoff and a higher confidence threshold
#' \dontrun{
#' contactsStrict <- contactSet(gene = "UBD", resnum = 25,
#'                              cutoff = 6, min_pLDDT = 70)
#' nrow(contactsStrict)
#' }
#'
#' @references
#' Jumper, J., et al. (2021). Highly accurate protein structure prediction with
#' AlphaFold. \emph{Nature} 596, 583-589.
#' \href{https://doi.org/10.1038/s41586-021-03819-2}{Link}
#'
#' Varadi, M., et al. (2022). AlphaFold Protein Structure Database: massively
#' expanding the structural coverage of protein-sequence space with
#' high-accuracy models. \emph{Nucleic Acids Research} 50, D439-D444.
#' \href{https://doi.org/10.1093/nar/gkab1061}{Link}
#'
#' @export
#' @seealso \code{\link{residueConstraint}}
contactSet <- function(gene, resnum, chain = "A", cutoff = 8,
                       min_pLDDT = 50) {
  # --- Check user input ------------------------------------------------------
  check_residue_args(gene = gene, resnum = resnum, chain = chain,
                     cutoff = cutoff, min_pLDDT = min_pLDDT)

  # --- Start analysis --------------------------------------------------------
  loaded <- load_residue_contacts(gene = gene, resnum = resnum, chain = chain,
                                  cutoff = cutoff, min_pLDDT = min_pLDDT)

  return(loaded$contacts)
}


# [END]
