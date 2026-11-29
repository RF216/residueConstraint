# Purpose:
#   Exported function visualizeConstraint(): colour an AlphaFold
#   structure by missense constraint z-score.
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   Requires the suggested package r3dmol; downloads the structure on
#   each call.

#' Colours an AlphaFold Structure by Missense Constraint
#'
#' A function that displays the AlphaFold structure of a protein as an
#' interactive 3D cartoon, with each scored residue coloured by its constraint
#' z-score on a red (negative, constrained) to white (zero) to blue (positive)
#' scale. Residues without a score are shown in grey. Requires the suggested
#' package \pkg{r3dmol}. A colour legend is displayed below the structure.
#'
#' @param gene A character string giving the HGNC gene symbol of a human gene
#' (e.g., "UBD").
#' @param results A data frame with columns \code{resnum} and \code{z}, such
#' as the output of \code{\link{fullStructuralConstraint}}.
#' @param chain A character string indicating the chain to colour. Default value
#' is "A".
#' @param z_limit A positive number. Scores at or beyond +/- this value receive
#' the full red or blue colour. Default value is 3.
#' @param taxon A positive integer giving the NCBI taxon ID of the organism.
#' Default value is 9606 (human).
#'
#' @return Returns an object of class "r3dmol" (an htmlwidget) that is displayed
#' in the RStudio viewer or browser.
#'
#' @examples
#' # Example 1:
#' # A hand-made results table (requires internet to download the structure)
#' \dontrun{
#' if (requireNamespace("r3dmol", quietly = TRUE)) {
#'   toyResults <- data.frame(resnum = 1:20, z = seq(-3, 3, length.out = 20))
#'   visualizeConstraint(gene = "UBD", results = toyResults)
#' }
#' }
#'
#' # Example 2:
#' # Using results calculated for every residue
#' \dontrun{
#' if (requireNamespace("r3dmol", quietly = TRUE)) {
#'   allResidues <- fullStructuralConstraint(gene = "UBD")
#'   visualizeConstraint(gene = "UBD", results = allResidues, z_limit = 2)
#' }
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
#' @seealso \code{\link{fullStructuralConstraint}}
visualizeConstraint <- function(gene, results, chain = "A", z_limit = 3,
                                taxon = 9606) {
  # --- Check user input ------------------------------------------------------
  if (! requireNamespace("r3dmol", quietly = TRUE)) {
    stop("Package 'r3dmol' is required for this function. Install it with ",
         "install.packages('r3dmol').")
  } else {
    ; # does nothing
  }
  check_gene(gene)

  if (! is.data.frame(results) || ! all(c("resnum", "z") %in% names(results))) {
    stop("results argument should be provided a data frame with columns ",
         "resnum and z, such as the output of fullStructuralConstraint().")
  } else {
    ; # does nothing
  }

  if (! is_single_number(z_limit) || z_limit <= 0) {
    stop("z_limit argument should be provided a positive number.")
  } else {
    ; # does nothing
  }

  # --- Start analysis --------------------------------------------------------
  results <- results[! is.na(results$z), ]

  # 1) Get the AlphaFold structure and convert it to PDB text for the viewer
  pdb <- get_alphafold_pdb(gene, taxon)
  tmp <- tempfile(fileext = ".pdb")
  on.exit(unlink(tmp))
  bio3d::write.pdb(pdb, file = tmp)
  pdb_txt <- paste(readLines(tmp), collapse = "\n")

  # 2) Map z scores to colors: red (negative) -> white (0) -> blue (positive)
  ramp <- grDevices::colorRamp(c("red", "white", "blue"))
  z_clipped <- pmax(pmin(results$z, z_limit), -z_limit)   # clip to +/- z_limit
  rgb_values <- ramp((z_clipped + z_limit) / (2 * z_limit))
  cols <- grDevices::rgb(rgb_values[ , 1], rgb_values[ , 2],
                         rgb_values[ , 3], maxColorValue = 255)

  # 3) Build the viewer: grey cartoon by default, then color each scored residue
  viewer <- r3dmol::r3dmol(backgroundColor = "white")
  viewer <- r3dmol::m_add_model(viewer, data = pdb_txt, format = "pdb")
  viewer <- r3dmol::m_set_style(
    viewer, style = r3dmol::m_style_cartoon(color = "#d9d9d9"))

  for (i in seq_along(results$resnum)) {
    viewer <- r3dmol::m_set_style(
      viewer,
      sel = r3dmol::m_sel(chain = chain, resi = results$resnum[i]),
      style = r3dmol::m_style_cartoon(color = cols[i]))
  }

  viewer <- r3dmol::m_zoom_to(viewer)

  # 4) Add a legend overlaid on the bottom-left of the viewer. (r3dmol fills the
  # viewport, so htmlwidgets::appendContent() would be pushed out of view.)
  legend_html <- sprintf(
    paste0(
      "<div style='font-family:sans-serif; font-size:12px;'>",
      "<div><b>Constraint z-score</b></div>",
      "<div style='width:220px; height:14px; border:1px solid #999; ",
      "background:linear-gradient(to right, red, white, blue);'></div>",
      "<div style='width:220px; display:flex; ",
      "justify-content:space-between;'>",
      "<span>&le; -%s</span><span>0</span><span>&ge; %s</span></div>",
      "<div style='margin-top:4px;'>",
      "<span style='display:inline-block; width:12px; height:12px; ",
      "background:#d9d9d9; border:1px solid #999; ",
      "vertical-align:middle;'></span> no score</div>",
      "</div>"),
    format(z_limit), format(z_limit))

  legend_js <- sprintf(
    paste0(
      "function(el) {",
      "  var old = el.querySelector('.constraint-legend');",
      "  if (old) { old.remove(); }",
      "  var box = document.createElement('div');",
      "  box.className = 'constraint-legend';",
      "  box.style.cssText = 'position:absolute; left:10px; bottom:10px; ",
      "z-index:10; padding:6px 8px; background:rgba(255,255,255,0.85); ",
      "border-radius:4px; pointer-events:none;';",
      "  box.innerHTML = \"%s\";",
      "  el.appendChild(box);",
      "}"),
    legend_html)
  viewer <- htmlwidgets::onRender(viewer, legend_js)

  return(viewer)
}

# [END]

