# Purpose:
#   Internal helper functions used by the exported functions of the
#   residueConstraint package (input checks, structure and contact
#   sets, gnomAD variants, mutation model and constraint scores).
# Author: Ryan Fu
# Date: 2026-11-03
# Version: 0.1.0

# --- Global constants --------------------------------------------------------

NUCLEOTIDES <- c("A", "C", "G", "T")
STOP_CODONS <- c("TAA", "TAG", "TGA")

# Web services
UNIPROT_SEARCH_URL <- "https://rest.uniprot.org/uniprotkb/search"
ALPHAFOLD_API_URL <- "https://alphafold.ebi.ac.uk/api/prediction/"
GNOMAD_API_URL <- "https://gnomad.broadinstitute.org/api"
GNOMAD_DATASET <- "gnomad_r2_1"
GNOMAD_REFERENCE_GENOME <- "GRCh37"
ENSEMBL_LOOKUP_URL <- "https://rest.ensembl.org/lookup/symbol/homo_sapiens/"
ENSEMBL_SEQUENCE_URL <- "https://rest.ensembl.org/sequence/id/"
USER_AGENT_STRING <- "residueConstraint (R package)"

# Mutation model: linear fit from summed missense mutability to expected
# number of missense variants, and simulation settings
MUTABILITY_SLOPE <- 6.42e6
MUTABILITY_INTERCEPT <- -0.18
N_SIMULATIONS <- 10000
SIMULATION_BATCH_SIZE <- 1000

# Three-letter to one-letter amino-acid codes (standard residues only)
ONE_LETTER_CODES <- c(ALA = "A", ARG = "R", ASN = "N", ASP = "D", CYS = "C",
                      GLN = "Q", GLU = "E", GLY = "G", HIS = "H", ILE = "I",
                      LEU = "L", LYS = "K", MET = "M", PHE = "F", PRO = "P",
                      SER = "S", THR = "T", TRP = "W", TYR = "Y", VAL = "V")


# --- General utilities -------------------------------------------------------

#' Path to a file shipped in inst/extdata
#' @noRd
extdata_path <- function(file) {
  path <- system.file("extdata", file, package = "residueConstraint")
  if (! nzchar(path)) {
    stop("Could not find '", file, "' in the residueConstraint package.")
  } else {
    ; # does nothing
  }
  return(path)
}

#' Read the genetic code shipped with the package
#'
#' @return A named character vector: names are upper-case codons, values are
#'   one-letter amino-acid codes (`*` for stop).
#' @noRd
#' @importFrom utils read.csv
#' @importFrom stats setNames
genetic_code <- function() {
  codon_table <- utils::read.csv(extdata_path("codon_table.csv"),
                                 stringsAsFactors = FALSE)
  code <- stats::setNames(as.character(codon_table$amino_acid),
                          toupper(codon_table$codon))
  return(code)
}


# --- Input validation --------------------------------------------------------

#' Check whether an object is a single, non-missing number
#' @noRd
is_single_number <- function(x) {
  return(is.numeric(x) && (length(x) == 1) && (! is.na(x)))
}

#' Check that a gene symbol is a single non-empty string
#' @noRd
check_gene <- function(gene) {
  if (! is.character(gene) || length(gene) != 1 || is.na(gene) ||
      ! nzchar(gene)) {
    stop("gene argument should be provided a character string indicating ",
         "the HGNC gene symbol.")
  } else {
    ; # does nothing
  }
  return(invisible(TRUE))
}

#' Check that a residue number is a single positive integer
#' @noRd
check_resnum <- function(resnum) {
  if (! is_single_number(resnum) || resnum < 1 || (resnum %% 1) != 0) {
    stop("resnum argument should be provided a positive integer indicating ",
         "the residue number.")
  } else {
    ; # does nothing
  }
  return(invisible(TRUE))
}

#' Check the arguments shared by the residue-level functions
#'
#' @param resnum A residue number, or NULL to skip the check.
#' @noRd
check_residue_args <- function(gene, resnum = NULL, chain, cutoff, min_pLDDT) {
  check_gene(gene)

  if (! is.null(resnum)) {
    check_resnum(resnum)
  } else {
    ; # does nothing: resnum is optional for whole-protein functions
  }

  if (! is.character(chain) || length(chain) != 1 || is.na(chain)) {
    stop("chain argument should be provided a character string indicating ",
         "the chain identifier.")
  } else {
    ; # does nothing
  }

  if (! is_single_number(cutoff) || cutoff <= 0) {
    stop("cutoff argument should be provided a positive number indicating ",
         "the distance cutoff in angstroms.")
  } else {
    ; # does nothing
  }

  if (! is_single_number(min_pLDDT) || min_pLDDT < 0 || min_pLDDT > 100) {
    stop("min_pLDDT argument should be provided a number between 0 and 100.")
  } else {
    ; # does nothing
  }

  return(invisible(TRUE))
}


# --- Structure and contact sets ----------------------------------------------

#' Download an AlphaFold structure for a gene
#'
#' Maps a gene symbol to a reviewed UniProt accession, looks up the AlphaFold
#' prediction, and reads the PDB file into R.
#'
#' @param gene HGNC gene symbol.
#' @param taxon NCBI taxon ID (default 9606, human).
#' @return A `pdb` object from [read.pdb()].
#' @noRd
#' @importFrom httr GET stop_for_status content write_disk user_agent
#' @importFrom jsonlite fromJSON
#' @importFrom bio3d read.pdb
get_alphafold_pdb <- function(gene, taxon = 9606) {
  # Convert the gene symbol to a reviewed UniProt accession number
  uniprot_query <- sprintf(
    "gene_exact:%s AND organism_id:%d AND reviewed:true", gene, taxon)
  uniprot <- httr::GET(UNIPROT_SEARCH_URL,
                       query = list(query = uniprot_query,
                                    fields = "accession",
                                    format = "json",
                                    size = 1))
  httr::stop_for_status(uniprot)
  uniprot_text <- httr::content(uniprot, as = "text", encoding = "UTF-8")
  res <- jsonlite::fromJSON(uniprot_text)$results
  if (NROW(res) == 0) {
    stop("No UniProt entry found for ", gene)
  } else {
    ; # does nothing
  }
  accession <- res$primaryAccession[1]

  # Obtain the AlphaFold download URL for that accession
  alphafold <- httr::GET(paste0(ALPHAFOLD_API_URL, accession))
  httr::stop_for_status(alphafold)
  alphafold_text <- httr::content(alphafold, as = "text", encoding = "UTF-8")
  info <- jsonlite::fromJSON(alphafold_text)

  # Download to a temp file, parse into R, delete the file
  tmp <- tempfile(fileext = ".pdb")
  on.exit(unlink(tmp))
  response <- httr::GET(info$pdbUrl[1],
                        httr::user_agent(USER_AGENT_STRING),
                        httr::write_disk(tmp, overwrite = TRUE))
  httr::stop_for_status(response)

  return(bio3d::read.pdb(tmp))
}

#' Select C-beta atoms (C-alpha for glycine) from a pdb atom table
#'
#' @param atom The `$atom` data frame of a `pdb` object.
#' @return The rows of `atom` that represent each residue's C-beta position.
#' @noRd
select_cb_atoms <- function(atom) {
  is_cb <- (atom$elety == "CB") |
    ((atom$resid == "GLY") & (atom$elety == "CA"))
  return(atom[is_cb, ])
}

#' Pairwise C-beta distance matrix
#'
#' Uses CB atoms (CA for glycine) and drops residues below a pLDDT threshold.
#'
#' @param atom The `$atom` data frame of a `pdb` object.
#' @param min_plddt Minimum pLDDT (stored in the B-factor column) to keep.
#' @return A square numeric matrix with rownames of the form
#'   `chain:RESNAMEnumber`.
#' @noRd
#' @importFrom stats dist
cb_distance_matrix <- function(atom, min_plddt = 0) {
  # Select beta carbons (alpha carbon for glycine), then apply pLDDT filter
  sel <- select_cb_atoms(atom)
  sel <- sel[sel$b >= min_plddt, ]

  coordinates <- as.matrix(sel[ , c("x", "y", "z")])
  rownames(coordinates) <- paste0(sel$chain, ":", sel$resid, sel$resno)

  # Produces the distance matrix
  return(as.matrix(stats::dist(coordinates)))
}

#' Residues in contact with a residue of interest
#'
#' @param D Distance matrix from `cb_distance_matrix()`.
#' @param atom The `$atom` data frame of a `pdb` object.
#' @param resno Residue number of the residue of interest.
#' @param chain Chain identifier.
#' @param cutoff Distance cutoff in angstroms.
#' @param min_plddt Minimum pLDDT, used for error reporting.
#' @return A data frame with columns `chain`, `resid`, `resno`, `dist_A`.
#' @noRd
contact_set <- function(D, atom, resno, chain = "A", cutoff = 8,
                        min_plddt = 50) {
  idx <- grep(sprintf("^%s:[A-Z]{3}%d$", chain, resno), rownames(D))

  if (length(idx) == 0) {
    # The residue is absent from the matrix: work out why, so that the
    # error message tells the user what to change
    candidates <- select_cb_atoms(atom)
    residue_atoms <- candidates[candidates$resno == resno &
                                  candidates$chain == chain, ]

    if (nrow(residue_atoms) == 0) {
      stop(sprintf(
        "Residue %d (chain %s) is missing: no CB/CA atom in the structure.",
        resno, chain))
    } else if (residue_atoms$b[1] < min_plddt) {
      stop(sprintf(
        "Residue %d (%s, chain %s) has pLDDT %.1f, below the minimum of %g.",
        resno, residue_atoms$resid[1], chain, residue_atoms$b[1], min_plddt))
    } else {
      ; # does nothing
    }
  } else {
    ; # does nothing
  }

  result <- D[idx, ]
  result <- result[result < cutoff]
  result_names <- names(result)

  contacts <- data.frame(
    chain = sub(":.*$", "", result_names),
    resid = sub("^.*:([A-Z]{3}).*$", "\\1", result_names),
    resno = as.integer(sub("^.*:[A-Z]{3}", "", result_names)),
    dist_A = round(x = unname(result), digits = 2),
    row.names = NULL)
  return(contacts)
}

#' Structure and contact set for one residue of a gene
#'
#' Shared first step of the residue-level exported functions.
#'
#' @inheritParams check_residue_args
#' @return A list with the `pdb` object (`protein`) and the contact set
#'   (`contacts`).
#' @noRd
load_residue_contacts <- function(gene, resnum, chain, cutoff, min_pLDDT) {
  protein <- get_alphafold_pdb(gene)
  dist_matrix <- cb_distance_matrix(protein$atom, min_pLDDT)
  contacts <- contact_set(dist_matrix, protein$atom, resnum, chain, cutoff,
                          min_pLDDT)
  return(list(protein = protein, contacts = contacts))
}


# --- Observed variation (gnomAD) ---------------------------------------------

#' Retrieve gnomAD variants for a gene
#'
#' Queries the gnomAD GraphQL API (r2.1, GRCh37) and keeps variants that pass
#' quality filters in the exome or genome callset.
#'
#' @param gene HGNC gene symbol.
#' @return A data frame of variants with an added integer column `aa_pos`.
#' @noRd
#' @importFrom httr POST stop_for_status content
#' @importFrom jsonlite fromJSON
get_gnomad_variants <- function(gene) {
  # Set up the query to access the gnomAD dataset online
  query <- sprintf('{
    gene(gene_symbol: "%s", reference_genome: %s) {
      variants(dataset: %s) {
        variant_id pos ref alt consequence hgvsc hgvsp
        exome  { ac an filters }
        genome { ac an filters }
      }
    }
  }', gene, GNOMAD_REFERENCE_GENOME, GNOMAD_DATASET)

  response <- httr::POST(GNOMAD_API_URL, body = list(query = query),
                         encode = "json")
  httr::stop_for_status(response)
  response_text <- httr::content(response, as = "text", encoding = "UTF-8")
  out <- jsonlite::fromJSON(response_text, flatten = TRUE)

  if (! is.null(out$errors)) {
    stop(out$errors$message[1])
  } else {
    ; # does nothing
  }
  vars <- out$data$gene$variants
  if (is.null(vars) || NROW(vars) == 0) {
    stop("No variants returned for ", gene)
  } else {
    ; # does nothing
  }

  # Protein position from HGVS, e.g. "p.Arg120Cys" -> 120
  hgvs_pattern <- "^p\\.[A-Za-z]{3}(\\d+).*$"
  vars$aa_pos <- as.integer(sub(hgvs_pattern, "\\1", vars$hgvsp))
  vars$aa_pos[! grepl("^p\\.[A-Za-z]{3}\\d+", vars$hgvsp)] <- NA

  # Only accept variants that pass quality filters
  is_pass <- function(filters) {
    return(is.null(filters) || length(filters) == 0)
  }
  exome_check <- vapply(vars$exome.filters, is_pass, logical(1))
  genome_check <- vapply(vars$genome.filters, is_pass, logical(1))
  keep <- (exome_check & (! is.na(vars$exome.ac))) |
    (genome_check & (! is.na(vars$genome.ac)))
  vars <- vars[keep, ]

  return(vars)
}

#' Count unique variants of one consequence type in a contact set
#'
#' @param contacts Data frame from `contact_set()`.
#' @param vars Data frame from `get_gnomad_variants()`.
#' @param consequence Consequence label, e.g. "missense_variant".
#' @return Number of unique variants at the contact residues.
#' @noRd
count_unique_variants <- function(contacts, vars, consequence) {
  # Keep only the requested consequence type
  vars <- vars[vars$consequence == consequence, ]

  # Find the number of unique variants at the contact residues
  positions <- unique(contacts$resno)
  hits <- vars[vars$aa_pos %in% positions, ]
  return(as.numeric(length(unique(hits$variant_id))))
}

#' Count observed missense variants in a contact set
#'
#' @param contacts Data frame from `contact_set()`.
#' @param vars Data frame from `get_gnomad_variants()`.
#' @return Number of unique missense variants at the contact residues.
#' @noRd
observed_missense_count <- function(contacts, vars) {
  return(count_unique_variants(contacts, vars, "missense_variant"))
}

#' Count observed synonymous variants in a contact set
#'
#' @inheritParams observed_missense_count
#' @return Number of unique synonymous variants at the contact residues.
#' @noRd
observed_synonymous_count <- function(contacts, vars) {
  return(count_unique_variants(contacts, vars, "synonymous_variant"))
}


# --- Expected variation (mutation model) -------------------------------------

#' Check whether an Ensembl transcript record is a MANE Select transcript
#'
#' Handles the MANE field being either one object or a list of objects.
#'
#' @param transcript One element of `Transcript` from the Ensembl lookup.
#' @return TRUE if the transcript carries a MANE object of type MANE_Select.
#' @noRd
is_mane_select <- function(transcript) {
  mane <- transcript$MANE
  result <- FALSE

  if (is.null(mane) || length(mane) == 0) {
    result <- FALSE
  } else {
    if (! is.null(mane$type)) {
      mane <- list(mane)
    } else {
      ; # does nothing: already a list of MANE objects
    }
    is_select <- vapply(mane, function(entry) {
      return(is.list(entry) &&
               isTRUE(grepl("MANE_Select", entry$type, fixed = TRUE)))
    }, logical(1))
    result <- any(is_select)
  }

  return(result)
}

#' Ensembl ID of the MANE Select transcript
#'
#' @param gene HGNC gene symbol (human only).
#' @return Ensembl transcript ID (character).
#' @noRd
#' @importFrom httr GET add_headers status_code content
#' @importFrom jsonlite fromJSON
get_mane_select <- function(gene) {
  ensembl <- httr::GET(paste0(ENSEMBL_LOOKUP_URL, gene),
                       query = list(expand = 1, mane = 1),
                       httr::add_headers("Content-Type" = "application/json"))
  status <- httr::status_code(ensembl)
  ensembl_text <- httr::content(ensembl, as = "text", encoding = "UTF-8")

  if (status != 200) {
    stop("Ensembl lookup failed for ", gene, " (HTTP ", status, "):\n",
         ensembl_text)
  } else {
    ; # does nothing
  }

  transcripts <- jsonlite::fromJSON(ensembl_text, simplifyVector = FALSE)
  hits <- Filter(is_mane_select, transcripts$Transcript)

  if (length(hits) == 0) {
    stop("No MANE Select transcript found for ", gene,
         ". Inspect the response with:\n",
         "  str(x$Transcript[[1]], max.level = 2)\n",
         "(MANE Select exists only for human genes, and not every gene ",
         "has one.)")
  } else {
    ; # does nothing
  }

  return(hits[[1]]$id)
}

#' Translate a coding sequence to protein
#'
#' @param cds Character string of DNA bases.
#' @return Amino-acid string (one-letter codes; `*` for stop, `X` for unknown).
#' @noRd
translate_cds <- function(cds) {
  lookup <- genetic_code()
  cds <- toupper(cds)

  # Translate codons
  starts <- seq(from = 1, to = nchar(cds) - 2, by = 3)
  codons <- substring(cds, starts, starts + 2)
  res <- unname(lookup[codons])

  # Replace unknown codons with X
  res[is.na(res)] <- "X"

  return(paste(res, collapse = ""))
}

#' Sanity checks for a coding sequence
#'
#' @param cds Character string of DNA bases.
#' @return One-row data frame of logical checks.
#' @noRd
check_cds <- function(cds) {
  n <- nchar(cds)
  div_by_three <- (n %% 3) == 0
  starts_atg <- substr(cds, 1, 3) == "ATG"
  ends_stop <- substr(cds, n - 2, n) %in% STOP_CODONS
  no_ambiguous_bases <- ! grepl("[^ACGT]", cds)

  # The translation is only meaningful when the length is a multiple of three
  if (div_by_three) {
    protein <- sub("\\*$", "", translate_cds(cds))
  } else {
    protein <- NA_character_
  }
  no_internal_stop <- div_by_three && (! grepl("\\*", protein))

  return(data.frame(div_by_three, starts_atg, ends_stop, no_internal_stop,
                    no_ambiguous_bases))
}

#' Amino-acid sequence of a structure chain
#'
#' @param pdb A `pdb` object.
#' @param chain Chain identifier.
#' @return Data frame with columns `resno` and `aa_code`.
#' @noRd
pdb_sequence <- function(pdb, chain = "A") {
  residues <- pdb$atom

  # CA atoms of the requested chain, first alternate location only
  is_ca <- (residues$type == "ATOM") & (residues$elety == "CA") &
    (residues$chain == chain)
  is_first_altloc <- is.na(residues$alt) | (residues$alt == "A")
  residues <- residues[is_ca & is_first_altloc, ]
  residues <- residues[! duplicated(paste(residues$resno, residues$insert)), ]

  aa_code <- unname(ONE_LETTER_CODES[residues$resid])
  aa_code[is.na(aa_code)] <- "X"   # non-standard residue

  return(data.frame(resno = residues$resno, aa_code = aa_code,
                    stringsAsFactors = FALSE))
}

#' Download and validate the MANE Select CDS for a gene
#'
#' Fetches the coding sequence from Ensembl, validates it, and checks that its
#' translation matches the structure residue by residue.
#'
#' @param gene HGNC gene symbol.
#' @param pdb A `pdb` object from `get_alphafold_pdb()`.
#' @param chain Chain identifier.
#' @return The CDS as an upper-case string.
#' @noRd
#' @importFrom httr GET add_headers status_code content
#' @importFrom utils capture.output
get_cds <- function(gene, pdb, chain = "A") {
  # --- 1. Obtain the MANE Select (canonical) transcript ---
  mane_id <- get_mane_select(gene)

  # --- 2. Download the CDS ---
  ensembl <- httr::GET(paste0(ENSEMBL_SEQUENCE_URL, mane_id),
                       query = list(type = "cds"),
                       httr::add_headers("Content-Type" = "text/plain"))
  if (httr::status_code(ensembl) != 200) {
    stop("Could not download the CDS for ", mane_id)
  } else {
    ; # does nothing
  }
  ensembl_text <- httr::content(ensembl, as = "text", encoding = "UTF-8")
  cds <- toupper(gsub("\\s", "", ensembl_text))

  # --- 3. Validate the CDS itself ---
  cds_checks <- check_cds(cds)
  if (! all(unlist(cds_checks))) {
    stop("CDS for ", mane_id, " failed checks:\n",
         paste(utils::capture.output(print(cds_checks)), collapse = "\n"))
  } else {
    ; # does nothing
  }

  # --- 4. Compare the translation to the structure, residue by residue ---
  protein <- sub("\\*$", "", translate_cds(cds))
  protein <- strsplit(protein, "")[[1]]
  sequence <- pdb_sequence(pdb, chain)
  if (nrow(sequence) == 0) {
    stop("No standard residues found for chain ", chain, " in the structure")
  } else {
    ; # does nothing
  }

  expected <- rep(NA_character_, nrow(sequence))
  ok_pos <- (sequence$resno >= 1) & (sequence$resno <= length(protein))
  expected[ok_pos] <- protein[sequence$resno[ok_pos]]
  bad <- is.na(expected) | (sequence$aa_code != expected)

  if (any(bad)) {
    first_bad <- which(bad)[1]
    stop(sprintf(paste0("%d of %d structure residues do not match the CDS ",
                        "translation of %s (first mismatch: residue %d, ",
                        "structure %s vs CDS %s)."),
                 sum(bad), nrow(sequence), mane_id, sequence$resno[first_bad],
                 sequence$aa_code[first_bad], expected[first_bad]))
  } else {
    ; # does nothing
  }

  return(cds)
}

#' Per-codon mutation probabilities
#'
#' Combines a trinucleotide mutation-rate table with the genetic code to give
#' expected synonymous, missense and nonsense mutability for every codon.
#'
#' @param cds Coding sequence.
#' @param upstream,downstream Flanking bases for the first/last codon
#'   (optional).
#' @return A list with `codons` (data frame), `synonymous` and `missense`
#'   totals.
#' @noRd
#' @importFrom utils read.csv
codon_mutability <- function(cds, upstream = NA_character_,
                             downstream = NA_character_) {
  gen_code <- genetic_code()
  tri_table <- utils::read.csv(extdata_path("mutation_rates.csv"),
                               stringsAsFactors = FALSE)

  # Long mutation table -> lookup matrix
  # (rows = reference trinucleotide, columns = alternate middle base)
  context <- toupper(as.character(tri_table$nucleotide))
  alt <- substr(toupper(as.character(tri_table$alt_nucleotide)), 2, 2)
  stopifnot(all(nchar(context) == 3), all(alt %in% NUCLEOTIDES),
            all(alt != substr(context, 2, 2)))
  mutation_probs <- matrix(NA_real_, nrow = length(unique(context)),
                           ncol = length(NUCLEOTIDES),
                           dimnames = list(unique(context), NUCLEOTIDES))
  mutation_probs[cbind(context, alt)] <- tri_table$rate

  # Codons and flanked sequence
  cds <- toupper(gsub("\\s", "", cds))
  cds_length <- nchar(cds)
  stopifnot((cds_length %% 3) == 0)
  n <- cds_length / 3
  padded <- c(toupper(upstream), strsplit(cds, "")[[1]], toupper(downstream))
  codons <- substring(cds, seq(from = 1, to = cds_length, by = 3),
                      seq(from = 3, to = cds_length, by = 3))
  ref_aa <- unname(gen_code[codons])

  # Pre-allocate the per-codon results
  syn <- numeric(n)
  mis <- numeric(n)
  non <- numeric(n)

  # Visit each codon position (k) and each possible alternate base
  for (k in seq_len(3)) {
    idx <- (3 * (seq_len(n) - 1)) + k
    ref <- substr(codons, k, k)
    tri <- paste0(padded[idx], ref, padded[idx + 2])
    tri[is.na(padded[idx]) | is.na(padded[idx + 2])] <- NA

    for (alt_base in NUCLEOTIDES) {
      p <- rep(0, n)
      ok <- (! is.na(tri)) & (ref != alt_base) &
        (tri %in% rownames(mutation_probs))
      p[ok] <- mutation_probs[tri[ok], alt_base]
      p[is.na(p)] <- 0

      new_codon <- codons
      substr(new_codon, k, k) <- alt_base
      new_aa <- unname(gen_code[new_codon])

      # Skip stop and ambiguous reference codons
      valid <- (! is.na(ref_aa)) & (! is.na(new_aa)) & (ref_aa != "*")
      syn <- syn + (p * (valid & (new_aa == ref_aa)))
      mis <- mis + (p * (valid & (new_aa != ref_aa) & (new_aa != "*")))
      non <- non + (p * (valid & (new_aa == "*")))
    }
  }

  codon_df <- data.frame(codon_index = seq_len(n), codon = codons,
                         aa = ref_aa, syn_mut = syn, mis_mut = mis,
                         nonsense_mut = non)
  return(list(codons = codon_df, synonymous = sum(syn), missense = sum(mis)))
}

#' Codon rows covered by a contact set
#'
#' Maps the residue numbers of a contact set onto rows of the per-codon table.
#' Residues beyond the CDS are dropped with a warning.
#'
#' @param contacts Data frame from `contact_set()`.
#' @param codon_df The `codons` element returned by `codon_mutability()`.
#' @return Integer vector of row indices into `codon_df`.
#' @noRd
contact_codon_index <- function(contacts, codon_df) {
  idx <- match(unique(contacts$resno), codon_df$codon_index)

  if (anyNA(idx)) {
    warning(sum(is.na(idx)),
            " contact residue(s) not found in codon_df; dropped.")
    idx <- idx[! is.na(idx)]
  } else {
    ; # does nothing
  }

  return(idx)
}

#' Simulation-based missense constraint z-score
#'
#' @param cds Coding sequence.
#' @param contacts Data frame from `contact_set()`.
#' @param obs_missense Observed missense count in the contact set.
#' @param slope,intercept Linear model converting summed mutability to
#'   expected variants.
#' @param n_perm Number of simulations.
#' @param batch Simulation batch size.
#' @param seed Optional RNG seed.
#' @return A list including the z-score `z`.
#' @noRd
#' @importFrom stats rmultinom sd
constraint_score <- function(cds, contacts, obs_missense,
                             slope = MUTABILITY_SLOPE,
                             intercept = MUTABILITY_INTERCEPT,
                             n_perm = N_SIMULATIONS,
                             batch = SIMULATION_BATCH_SIZE,
                             seed = NULL) {
  # --- Stage A: per-codon mutability ---
  codon_mut <- codon_mutability(cds)
  if (! is.null(seed)) {
    set.seed(seed)
  } else {
    ; # does nothing: use the current RNG state
  }
  codon_df <- codon_mut$codons

  # --- Stage B: transcript-level expected missense count ---
  t_e <- (slope * codon_mut$missense) + intercept
  size <- max(0, round(t_e))

  # --- Stage C: normalize, simulate, count within the contact set ---
  p <- codon_df$mis_mut / sum(codon_df$mis_mut)
  idx <- contact_codon_index(contacts, codon_df)

  # Run in batches to keep memory manageable
  # (the simulation matrix is n_residues x batch)
  sim_counts <- numeric(n_perm)
  done <- 0
  while (done < n_perm) {
    b <- min(batch, n_perm - done)
    sim <- stats::rmultinom(n = b, size = size, prob = p)
    sim_counts[seq(from = done + 1, to = done + b)] <-
      colSums(sim[idx, , drop = FALSE])
    done <- done + b
  }

  m_e <- mean(x = sim_counts, na.rm = FALSE)
  m_sigma <- stats::sd(x = sim_counts, na.rm = FALSE)
  z <- (obs_missense - m_e) / m_sigma

  out <- list(t_e = t_e, n_residues = length(idx),
              m_o = obs_missense, m_e = m_e, m_sigma = m_sigma, z = z)

  return(out)
}

#' Binomial, empirical and normal p-values for missense depletion
#'
#' @inheritParams constraint_score
#' @return A list including `p_binom`, `p_emp` and `p_norm`.
#' @noRd
#' @importFrom stats pbinom rbinom pnorm
constraint_pvalues <- function(cds, contacts, obs_missense,
                               slope = MUTABILITY_SLOPE,
                               intercept = MUTABILITY_INTERCEPT,
                               n_perm = N_SIMULATIONS, seed = NULL) {
  if (! is.null(seed)) {
    set.seed(seed)
  } else {
    ; # does nothing: use the current RNG state
  }
  codon_mut <- codon_mutability(cds)
  codon_df <- codon_mut$codons

  # Same expected count and codon probabilities as constraint_score()
  t_e <- (slope * codon_mut$missense) + intercept
  size <- max(0, round(t_e))
  p <- codon_df$mis_mut / sum(codon_df$mis_mut)

  idx <- contact_codon_index(contacts, codon_df)
  # Share of expected variants landing in this contact set
  set_prob <- sum(p[idx])

  # Exact: null count ~ Binomial(size, set_prob)
  p_binom <- stats::pbinom(q = obs_missense, size = size, prob = set_prob)

  # Empirical: draw the set's count directly
  # (same distribution as the multinomial marginal)
  sim_counts <- stats::rbinom(n = n_perm, size = size, prob = set_prob)
  p_emp <- (sum(sim_counts <= obs_missense) + 1) / (n_perm + 1)

  # Normal approximation using the analytic mean and sd
  m_e <- size * set_prob
  m_sigma <- sqrt((size * set_prob) * (1 - set_prob))
  z_exact <- (obs_missense - m_e) / m_sigma
  p_norm <- stats::pnorm(q = z_exact)

  return(list(p_binom = p_binom, p_emp = p_emp, p_norm = p_norm,
              m_e = m_e, m_sigma = m_sigma, z_analytic = z_exact))
}

# [END]

