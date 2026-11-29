# Purpose:
#   Exported function getClinvarVariants(): ClinVar variants at a
#   residue.
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   Downloads every ClinVar record of the gene, so it is slow for genes
#   with many records.

# --- Global constants --------------------------------------------------------

# NCBI Entrez limits and politeness settings
ESEARCH_MAX_IDS <- 10000       # esearch returns at most this many IDs per call
EFETCH_CHUNK_SIZE <- 100       # number of ClinVar IDs fetched per request
EFETCH_PAUSE_SECONDS <- 0.4    # pause between requests (NCBI rate limit)

# XPath queries for the ClinVar VCV XML records
XPATH_SIGNIFICANCE <- paste0(".//GermlineClassification/Description | ",
                             ".//ClinicalSignificance/Description")
XPATH_REVIEW_STATUS <- paste0(".//GermlineClassification/ReviewStatus | ",
                              ".//ClinicalSignificance/ReviewStatus")
XPATH_CONDITION <- paste0(
  ".//RCVAccession/ClassifiedConditionList/ClassifiedCondition | ",
  ".//Trait/Name/ElementValue[@Type='Preferred']")


# --- Internal helper ---------------------------------------------------------

#' Parse one ClinVar VariationArchive node into a one-row data frame
#'
#' @param variant An `xml_node` for a `VariationArchive` element.
#' @return A one-row data frame with the variation ID, protein change(s),
#'   condition(s), clinical significance and review status.
#' @noRd
#' @importFrom xml2 xml_find_all xml_attr xml_text
#' @importFrom stats na.omit
parse_clinvar_variant <- function(variant) {
  # Protein HGVS annotations (all transcripts/isoforms): use the attribute,
  # with the expression text as a fallback
  protein_nodes <- xml2::xml_find_all(variant, ".//ProteinExpression")
  change_attr <- xml2::xml_attr(protein_nodes, "change")
  expression_nodes <- xml2::xml_find_all(protein_nodes, "./Expression")
  change_text <- sub("^.*:", "", xml2::xml_text(expression_nodes))
  protein_changes <- unique(stats::na.omit(c(change_attr, change_text)))

  # Clinical significance
  significance <- xml2::xml_text(xml2::xml_find_all(variant,
                                                    XPATH_SIGNIFICANCE))

  # Review status (for quality assessment)
  review_status <- xml2::xml_text(xml2::xml_find_all(variant,
                                                     XPATH_REVIEW_STATUS))

  # Clinically classified condition
  condition <- xml2::xml_text(xml2::xml_find_all(variant, XPATH_CONDITION))

  # Variation ID
  variation_id <- xml2::xml_attr(variant, "VariationID")

  parsed <- data.frame(
    variation_id = variation_id,
    protein_change = paste(protein_changes, collapse = ";"),
    condition = paste(unique(condition), collapse = ";"),
    clinical_significance = paste(unique(significance), collapse = ";"),
    review_status = paste(unique(review_status), collapse = ";"),
    stringsAsFactors = FALSE)

  return(parsed)
}

#' Retrieves ClinVar Variants at a Residue
#'
#' A function that downloads all ClinVar records for a gene from NCBI and
#' returns those whose protein-level change affects the given residue. This
#' allows the constraint of a residue to be compared against known clinical
#' annotations.
#'
#' @param gene A character string giving the HGNC gene symbol (e.g., "UBD").
#' @param resnum A positive integer indicating the residue (amino-acid position)
#' of interest.
#'
#' @return Returns a data frame with one row per ClinVar variant at the residue.
#' \itemize{
#'   \item variation_id - A value of class "character" giving the ClinVar
#'   variation ID.
#'   \item protein_change - A value of class "character" giving the HGVS protein
#'   change(s), separated by ";".
#'   \item condition - A value of class "character" giving the associated
#'   condition(s).
#'   \item clinical_significance - A value of class "character" giving the
#'   clinical classification(s).
#'   \item review_status - A value of class "character" giving the ClinVar
#'   review status.
#'   \item AA_pos - A value of class "character" giving the amino-acid
#'   position(s) parsed from the protein change.
#' }
#' An error is raised if no ClinVar records are found for the gene.
#'
#' @examples
#' # Note: this example queries NCBI Entrez and requires an internet connection,
#' # so it is wrapped in \dontrun{}.
#' # Example 1:
#' # ClinVar variants at residue 1699 of BRCA1
#' \dontrun{
#' clinvar <- getClinvarVariants(gene = "BRCA1", resnum = 1699)
#' clinvar[, c("protein_change", "clinical_significance")]
#' }
#'
#' @references
#' Landrum, M. J., et al. (2018). ClinVar: improving access to variant
#' interpretations and supporting evidence. \emph{Nucleic Acids Research} 46,
#' D1062-D1067. \href{https://doi.org/10.1093/nar/gkx1153}{Link}
#'
#' @export
#' @importFrom rentrez entrez_search entrez_fetch
#' @importFrom xml2 read_xml xml_find_all xml_attr xml_text
getClinvarVariants <- function(gene, resnum) {
  # --- Check user input ------------------------------------------------------
  check_gene(gene)
  check_resnum(resnum)

  # --- Start analysis --------------------------------------------------------
  # 1) Search ClinVar for all records of the gene
  term <- paste0(gene, "[gene]")
  clinvar_search <- rentrez::entrez_search(db = "clinvar",
                                           term = term,
                                           use_history = TRUE,
                                           retmax = ESEARCH_MAX_IDS)

  if (length(clinvar_search$ids) == 0) {
    stop("No ClinVar records found for gene: ", gene)
  } else {
    ; # does nothing
  }

  # 2) Collect all IDs (esearch returns at most ESEARCH_MAX_IDS per call, so
  # page through the rest). The list of pages is pre-allocated.
  n_records <- as.integer(clinvar_search$count)
  n_pages <- ceiling(n_records / ESEARCH_MAX_IDS)
  pages <- vector("list", max(1, n_pages))
  pages[[1]] <- clinvar_search$ids
  n_fetched <- length(clinvar_search$ids)

  for (page in seq_len(n_pages)[-1]) {
    if (n_fetched >= n_records) {
      break
    } else {
      ; # does nothing: more IDs remain
    }
    more <- rentrez::entrez_search(db = "clinvar", term = term,
                                   retmax = ESEARCH_MAX_IDS,
                                   retstart = n_fetched)$ids
    if (length(more) == 0) {
      break
    } else {
      pages[[page]] <- more
      n_fetched <- n_fetched + length(more)
    }
  }
  ids <- unlist(pages)

  # 3) Retrieve the full ClinVar records, fetching explicit IDs in chunks
  starts <- seq(from = 1, to = length(ids), by = EFETCH_CHUNK_SIZE)
  records <- character(length(starts))   # pre-allocated
  for (i in seq_along(starts)) {
    chunk <- ids[starts[i]:min(starts[i] + (EFETCH_CHUNK_SIZE - 1),
                               length(ids))]
    # is_variationid is required for the vcv record type with VariationIDs
    records[i] <- rentrez::entrez_fetch(db = "clinvar",
                                        id = chunk,
                                        rettype = "vcv",
                                        is_variationid = "true",
                                        retmode = "xml")
    Sys.sleep(EFETCH_PAUSE_SECONDS)
  }

  # 4) Parse the XML and extract the variant information
  doc <- lapply(records, xml2::read_xml)
  variants <- unlist(lapply(doc, xml2::xml_find_all, ".//VariationArchive"),
                     recursive = FALSE)
  if (length(variants) == 0) {
    stop("No variant records found in ClinVar XML for gene: ", gene)
  }

  results <- do.call(rbind, lapply(variants, parse_clinvar_variant))

  # 5) Extract the amino-acid position(s), one per protein change
  results$AA_pos <- vapply(strsplit(results$protein_change, ";"), function(x) {
    protein_changes <- x[grepl("^p\\.", x)]
    positions <- sub("^p\\.[A-Za-z*]+([0-9]+).*", "\\1", protein_changes)
    return(paste(unique(positions), collapse = ";"))
  }, character(1))

  # 6) Keep variants for which ANY listed position matches the residue
  matches_residue <- vapply(strsplit(results$AA_pos, ";"), function(positions) {
    return(resnum %in% as.numeric(positions))
  }, logical(1))
  results <- results[matches_residue, ]

  return(results)
}

# [END]
