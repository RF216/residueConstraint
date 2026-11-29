## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.align = "center"
)

# Most chunks download data (UniProt, AlphaFold, gnomAD, Ensembl, ClinVar), so
# they are only evaluated when an internet connection is available.
online <- requireNamespace("curl", quietly = TRUE) && curl::has_internet()

## ----install, eval = FALSE----------------------------------------------------
# install.packages("devtools")
# devtools::install_github("<your-github-user>/residueConstraint",
#                          build_vignettes = TRUE)
# library("residueConstraint")

## ----browse, eval = FALSE-----------------------------------------------------
# ls("package:residueConstraint")
# browseVignettes("residueConstraint")

## ----load, eval = TRUE--------------------------------------------------------
library(residueConstraint)

## ----contact, eval = online---------------------------------------------------
contacts <- contactSet(gene = "UBD", resnum = 25)
head(contacts)
nrow(contacts)

## ----contact-strict, eval = online--------------------------------------------
strict <- contactSet(gene = "UBD", resnum = 25, cutoff = 8, min_pLDDT = 50)
nrow(strict)

