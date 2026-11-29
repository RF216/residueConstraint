
<!-- README.md is generated from README.Rmd. Please edit that file -->

# residueConstraint

This is an R package developed by Ryan Fu for BCB410H (Applied
Bioinformatics), University of Toronto.

<!-- badges: start -->

[![CodeFactor](https://www.codefactor.io/repository/github/bcb410-2026/ryan_fu/badge)](https://www.codefactor.io/repository/github/bcb410-2026/ryan_fu)
[![GitHub
issues](https://img.shields.io/github/issues/bcb410-2026/Ryan_Fu)](https://github.com/bcb410-2026/Ryan_Fu/issues)
[![License](https://img.shields.io/badge/license-MIT-green)](./LICENSE)
![GitHub language
count](https://img.shields.io/github/languages/count/bcb410-2026/Ryan_Fu)
![GitHub commit activity
(branch)](https://img.shields.io/github/commit-activity/y/bcb410-2026/Ryan_Fu/main)

<!-- badges: end -->

## Description

`residueConstraint` is an R package that calculates and visualizes the
structural constraint at each amino acid position of a protein for the
purpose of variant effect prediction.This tool inputs a gene/transcript
and seeks to assign structural constraint scores to the residues in the
protein, using a method and workflow developed in Li et al. 2022.
Structural constraint scores refer to how evolutionarily constrained
that residue is, or in other words how often variation appears at that
site. By assigning structural constraint scores, we can infer whether or
not missense mutations that that site are likely pathogenic or benign, a
major hurdle in the treatment of genetic diseases (with residues with
higher structural constraint being more likely pathogenic). This tool
seeks to improve upon their method by 1) accounting for allele frequency
in its calculations of observed missense mutations, 2) using the more
current gnomAD datasets, and 3) providing an external visualization tool
to visualize the location of constrained residues. The
`residueConstraint` package was developed using R version 4.4.3
(2025-02-28), Platform: x86_64-apple-darwin20, and macOS Sequoia 15.7.3.

## Installation

To install the latest version of the package:

``` r
install.packages("devtools")
library("devtools")
devtools::install_github("RF216/residueConstraint", build_vignettes = TRUE)
library("residueConstraint")
```

## Overview

``` r
ls("package:residueConstraint")
browseVignettes("residueConstraint")
```

`residueConstraint` contains 6 functions.

1.  ***contactSet*** for obtaining a contact set for a specific residue
    in the protein, based on a distance cutoff and minimum pLDDT cutoff.

2.  ***residueConstraint*** for calculating the missense structural
    constraint score of a residue. It does this by comparing the number
    of observed gnomAD missense variants in the given contact set with
    the expected number of missense variants, calculated by simulation.

3.  ***residueConstraintSignificance*** for calculating a p-value to
    determine the significance of each residue’s constraint score.

4.  ***fullStructuralConstraint*** for performing the previous functions
    for all residues.

5.  ***getClinvarVariants*** for retrieving ClinVar data for that
    specific residue, so that the constraint score can be compared with
    experimental and clinical evidence.

6.  ***visualizeConstraint*** for visualizing and labelling the
    AlphaFold structure by constraint z-score in an interactive 3D
    viewer.

The package also uses two reference tables in `inst/extdata`: a codon
table (`codon_table.csv`) and a table of trinucleotide mutation rates
(`mutation_rates.csv`). Refer to the package vignette for a tutorial
with worked examples. ***Important Note: *** This package relies on
online databases such as ensembl and genomAD. Functions may fail,
particularly if ensembl is down.

## Contributions

The author of the package is Ryan Fu. *contactSet* finds contacts using
C-beta distances between residues of the predicted AlphaFold structure,
filtered by pLDDT confidence. It uses `bio3d` to read the structure,
`stats` to compute the distance matrix, and `httr` and `jsonlite` to map
the gene symbol to a reviewed UniProt accession and to locate the
AlphaFold model. *residueConstraint* retrieves variants from the gnomAD
GraphQL API using `httr` and `jsonlite`, and the MANE Select coding
sequence from the Ensembl REST API. It simulates the expected number of
missense variants in the contact set using a trinucleotide mutation-rate
table (`mutation_rates.csv`) taken from from Li et al. (2022), and a
codon table (`codon_table.csv`), with `stats` used for random number
generation. *residueConstraintSignificance* computes p value for each
residue. *fullStructuralConstraint* applies these calculations to every
residue, downloading the data once, and applied the Benjamini-Hochberg
method from `stats::p.adjust` to adjust the p values.
*getClinvarVariants* obtains NCBI ClinVar data for a user specified
residue with `rentrez` and returns the data with `xml2`.
*visualizeConstraint* uses `r3dmol` to visualize the structure and
`grDevices::colorRamp` to colour in the z-scores. Generative AI,
specifically Claude, was used to confirm the package met the
requirements for an R package as well as ensuring the code was in line
with BCB410 coding principles. Claude was also used to help generate
test cases, including generation of the toy dataset.

## References

- Cunningham, F., et al. (2022). Ensembl 2022. *Nucleic Acids Research*
  50, D988-D995. <https://doi.org/10.1093/nar/gkab1049>

- Grant, B. J., A. P. C. Rodrigues, K. M. ElSawy, J. A. McCammon
  and L. S. D. Caves (2006). Bio3D: an R package for the comparative
  analysis of protein structures. *Bioinformatics* 22, 2695-2696.
  <https://doi.org/10.1093/bioinformatics/btl461>

- Jumper, J., et al. (2021). Highly accurate protein structure
  prediction with AlphaFold. *Nature* 596, 583-589.
  <https://doi.org/10.1038/s41586-021-03819-2>

- Karczewski, K. J., et al. (2020). The mutational constraint spectrum
  quantified from variation in 141,456 humans. *Nature* 581, 434-443.
  <https://doi.org/10.1038/s41586-020-2308-7>

- Landrum, M. J., et al. (2018). ClinVar: improving access to variant
  interpretations and supporting evidence. *Nucleic Acids Research* 46,
  D1062-D1067. <https://doi.org/10.1093/nar/gkx1153>

- Li, B., D. M. Roden and J. A. Capra (2022). The 3D mutational
  constraint on amino acid sites in the human proteome. *Nature
  Communications* 13,

  3273. <https://doi.org/10.1038/s41467-022-30936-x>

- Morales, J., et al. (2022). A joint NCBI and EMBL-EBI transcript set
  for clinical genomics and research. *Nature* 604, 310-315.
  <https://doi.org/10.1038/s41586-022-04558-8>

- Ooms, J. (2014). The jsonlite package: a practical and consistent
  mapping between JSON data and R objects. *arXiv:1403.2805*.
  <https://arxiv.org/abs/1403.2805>

- The UniProt Consortium (2023). UniProt: the Universal Protein
  Knowledgebase in 2023. *Nucleic Acids Research* 51, D523-D531.
  <https://doi.org/10.1093/nar/gkac1052>

- Varadi, M., et al. (2022). AlphaFold Protein Structure Database:
  massively expanding the structural coverage of protein-sequence space
  with high-accuracy models. *Nucleic Acids Research* 50, D439-D444.
  <https://doi.org/10.1093/nar/gkab1061>

- *r3dmol: Create Interactive 3D Visualizations of Molecular Data*. R
  package. <https://CRAN.R-project.org/package=r3dmol>

## Acknowledgements

This package was developed as part of an assessment for BCB410H: Applied
Bioinformatics course at the University of Toronto, Toronto, CANADA.
`residueConstraint` welcomes issues, enhancement requests, and other
contributions. To submit an issue, use the [GitHub
issues](https://github.com/bcb410-2026/Ryan_Fu/issues). Many thanks to
those who provided feedback to improve this package.

## Package Structure

The package tree structure is provided below.

``` r
- residueConstraint
  |- residueConstraint.Rproj
  |- DESCRIPTION
  |- NAMESPACE
  |- LICENSE
  |- LICENSE.md
  |- README.md
  |- inst
    |- extdata
      |- codon_table.csv
      |- mutation_rates.csv
      |- overview.png
      |- package_structure.png
  |- man
    |- contactSet.Rd
    |- fullStructuralConstraint.Rd
    |- getClinvarVariants.Rd
    |- residueConstraint.Rd
    |- residueConstraint-package.Rd
    |- residueConstraintSignificance.Rd
    |- visualizeConstraint.Rd
  |- R
    |- contactSet.R
    |- fullStructuralConstraint.R
    |- getClinvarVariants.R
    |- helpers.R
    |- residueConstraint.R
    |- residueConstraint-package.R
    |- residueConstraintSignificance.R
    |- visualizeConstraint.R
  |- vignettes
    |- residueConstraintVignette.Rmd
  |- tests
    |- testthat.R
    |- testthat
      |- helper-toy-data.R
      |- test-contactSet.R
      |- test-fullStructuralConstraint.R
      |- test-getClinvarVariants.R
      |- test-helpers.R
      |- test-residueConstraint.R
      |- test-residueConstraintSignificance.R
      |- test-visualizeConstraint.R
```
