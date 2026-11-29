# Purpose:
#   Package-level documentation and namespace imports for
#   residueConstraint.
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0
# Bugs and Issues:
#   None known.

#' @keywords internal
"_PACKAGE"

#' @importFrom httr GET POST content status_code stop_for_status add_headers
#' @importFrom httr write_disk user_agent
#' @importFrom jsonlite fromJSON
#' @importFrom bio3d read.pdb
#' @importFrom rentrez entrez_search entrez_fetch
#' @importFrom xml2 read_xml xml_find_all xml_attr xml_text
#' @importFrom stats setNames dist sd rmultinom pbinom rbinom pnorm p.adjust
#' @importFrom stats na.omit
#' @importFrom utils read.csv capture.output
NULL

# [END]
