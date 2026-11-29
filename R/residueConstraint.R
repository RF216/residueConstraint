# Purpose:
#   Exported function residueConstraint(): missense
#   constraint z-score of one residue.
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   Depends on live web services, so it errors if the service is down or
#   the host is blocked.

#' Calculates Residue-Level Missense Constraint (z-score)
#'
#' A function that compares the number of observed gnomAD missense variants in
#' the structural contact set of a residue with the number expected under a
#' mutation-rate model of the gene's MANE Select transcript. The expected count
#' is obtained by simulation, and the result is summarised as a z-score.
#' Negative z-scores indicate fewer missense variants than expected
#' (constraint); positive z-scores indicate more.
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
#' @return Returns a value of class "numeric" giving the z-score of the
#' observed missense count relative to the simulated expectation.
#'
#' @examples
#' # Note: examples that query UniProt, AlphaFold, gnomAD, Ensembl or ClinVar
#' # require an internet connection and are therefore wrapped in \dontrun{}.
#' # Example 1:
#' # Constraint of residue 25 of FAT10 (gene UBD)
#' \dontrun{
#' z <- residueConstraint(gene = "UBD", resnum = 25)
#' z
#' }
#'
#' # Example 2:
#' # Using a larger contact radius
#' \dontrun{
#' zWide <- residueConstraint(gene = "UBD", resnum = 25, cutoff = 10)
#' zWide
#' }
#'
#' @references
#' Li, B., Roden, D. M. and Capra, J. A. (2022). The 3D mutational constraint
#' on amino acid sites in the human proteome. \emph{Nature Communications} 13,
#' 3273. \href{https://doi.org/10.1038/s41467-022-30936-x}{Link}
#'
#' Karczewski, K. J., et al. (2020). The mutational constraint spectrum
#' quantified from variation in 141,456 humans. \emph{Nature} 581, 434-443.
#' \href{https://doi.org/10.1038/s41586-020-2308-7}{Link}
#'
#' Jumper, J., et al. (2021). Highly accurate protein structure prediction with
#' AlphaFold. \emph{Nature} 596, 583-589.
#' \href{https://doi.org/10.1038/s41586-021-03819-2}{Link}
#'
#' Varadi, M., et al. (2022). AlphaFold Protein Structure Database: massively
#' expanding the structural coverage of protein-sequence space with
#' high-accuracy models. \emph{Nucleic Acids Research} 50, D439-D444.
#' \href{https://doi.org/10.1093/nar/gkab1061}{Link}
#'
#' Morales, J., et al. (2022). A joint NCBI and EMBL-EBI transcript set for
#' clinical genomics and research. \emph{Nature} 604, 310-315.
#' \href{https://doi.org/10.1038/s41586-022-04558-8}{Link}
#'
#' @export
#' @seealso \code{\link{residueConstraintSignificance}},
#' \code{\link{fullStructuralConstraint}}
residueConstraint <- function(gene, resnum, chain = "A", cutoff = 8,
                              min_pLDDT = 50) {
  # --- Check user input ------------------------------------------------------
  check_residue_args(gene = gene, resnum = resnum, chain = chain,
                     cutoff = cutoff, min_pLDDT = min_pLDDT)

  # --- Start analysis --------------------------------------------------------
  # 1) Obtain the structure and the contact set of the residue
  loaded <- load_residue_contacts(gene = gene, resnum = resnum, chain = chain,
                                  cutoff = cutoff, min_pLDDT = min_pLDDT)

  # 2) Obtain the observed missense variants in the contact set
  gnomad_vars <- get_gnomad_variants(gene)
  obs_missense <- observed_missense_count(loaded$contacts, gnomad_vars)

  # 3) Calculate the score
  cds <- get_cds(gene, loaded$protein)
  score <- constraint_score(cds, loaded$contacts, obs_missense)

  return(score$z)
}

# [END]
