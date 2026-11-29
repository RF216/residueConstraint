# Purpose:
#   Exported function fullStructuralConstraint(): z-scores and adjusted
#   p-values for every confident residue of a protein.
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   Depends on live web services, so it errors if the service is down or
#   the host is blocked.
#   Slow for large proteins (the simulation runs once per residue).

#' Calculates Missense Constraint for Every Residue of a Protein
#'
#' A function that applies \code{\link{residueConstraint}} and
#' \code{\link{residueConstraintSignificance}} to every residue of a protein
#' structure, downloading the structure, variants and transcript only once.
#' P-values are adjusted for multiple testing across all tested residues using
#' the Benjamini-Hochberg method.
#'
#' @param gene A character string giving the HGNC gene symbol of a human gene
#' (e.g., "UBD").
#' @param chain A character string indicating the chain of the structure to use.
#' Default value is "A".
#' @param cutoff A positive number indicating the C-beta distance cutoff, in
#' angstroms, used to define a contact. Default value is 8.
#' @param min_pLDDT A number between 0 and 100 indicating the minimum AlphaFold
#' pLDDT confidence for a residue to be included. Default value is 50.
#'
#' @return Returns a data frame with one row per residue that could be scored.
#' Residues that are missing or fall below \code{min_pLDDT} are skipped.
#' \itemize{
#'   \item resnum - A value of class "integer" indicating the residue number.
#'   \item z - A value of class "numeric" indicating the constraint z-score.
#'   \item p_value - A value of class "numeric" indicating the binomial p-value.
#'   \item p_adj - A value of class "numeric" indicating the Benjamini-Hochberg
#'   adjusted p-value.
#' }
#'
#' @examples
#' # Note: examples that query UniProt, AlphaFold, gnomAD, Ensembl or ClinVar
#' # require an internet connection and are therefore wrapped in \dontrun{}.
#' # Example 1:
#' # Constraint of every residue of FAT10 (gene UBD)
#' \dontrun{
#' allResidues <- fullStructuralConstraint(gene = "UBD")
#' head(allResidues)
#' # Residues significant after multiple-testing correction
#' allResidues[allResidues$p_adj < 0.05, ]
#' }
#'
#' # Example 2:
#' # Visualise the result on the 3D structure
#' \dontrun{
#' if (requireNamespace("r3dmol", quietly = TRUE)) {
#'   allResidues <- fullStructuralConstraint(gene = "UBD")
#'   visualizeConstraint(gene = "UBD", results = allResidues)
#' }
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
#' @importFrom stats p.adjust
#' @seealso \code{\link{visualizeConstraint}}
fullStructuralConstraint <- function(gene, chain = "A", cutoff = 8,
                                     min_pLDDT = 50) {
  # --- Check user input ------------------------------------------------------
  check_residue_args(gene = gene, resnum = NULL, chain = chain,
                     cutoff = cutoff, min_pLDDT = min_pLDDT)

  # --- Start analysis --------------------------------------------------------
  # 1) Obtain the structure and a list of residues
  protein <- get_alphafold_pdb(gene)
  dist_matrix <- cb_distance_matrix(protein$atom, min_pLDDT)
  chain_residues <- rownames(dist_matrix)
  chain_residues <- chain_residues[startsWith(chain_residues,
                                              paste0(chain, ":"))]
  resnums <- sort(x = unique(as.integer(sub("^.*:[A-Z]{3}", "",
                                            chain_residues))),
                  decreasing = FALSE)

  # 2) Obtain the observed variants and the coding sequence (once per gene)
  gnomad_vars <- get_gnomad_variants(gene)
  cds <- get_cds(gene, protein)

  # 3) Calculate the score and p-value for each residue
  rows <- lapply(resnums, function(resnum) {
    row <- NULL

    # Residues without a valid contact set are skipped
    contacts <- tryCatch(
      contact_set(dist_matrix, protein$atom, resnum, chain, cutoff,
                  min_pLDDT),
      error = function(e) {
        return(NULL)
      })

    if (! is.null(contacts)) {
      obs_missense <- observed_missense_count(contacts, gnomad_vars)
      score <- constraint_score(cds, contacts, obs_missense)
      pvalues <- constraint_pvalues(cds, contacts, obs_missense)
      row <- data.frame(resnum = resnum, z = score$z,
                        p_value = pvalues$p_binom)
    } else {
      ; # does nothing: no row is returned for this residue
    }

    return(row)
  })
  results <- do.call(rbind, rows)

  # 4) Benjamini-Hochberg correction across all tested residues
  results$p_adj <- stats::p.adjust(p = results$p_value, method = "BH")

  return(results)
}

# [END]
