
<!-- README.md is generated from README.Rmd. Please edit that file -->

{r, include = FALSE} knitr::opts_chunk\$set(collapse = TRUE, comment =
“\#\>”, fig.path = “man/figures/”, out.width = “100%”)

# heightscomp <img src="man/figures/compendium-sticker.png" align="right" style="float:right; height:120px;"/>

<!-- badges: start -->

[![License: GPL (\>=
2)](https://img.shields.io/badge/License-GPL%20%28%3E%3D%202%29-blue.svg)](https://choosealicense.com/licenses/gpl-2.0/)
<!-- badges: end -->

## Overview

This research compendium contains the code behind the MSc. project of
Lucrezia Ferrante.

## Content

- [DESCRIPTION](DESCRIPTION): project metadata and dependencies
- [make.R](make.R): main script; runs the whole workflow in order
- [R/](R/): helper functions, loaded with devtools::load_all()
- [analyses/](analyses/): numbered R scripts, run in order by make.R
- [data/raw-data/](data/raw-data/): original field data (never edited)
- [data/derived-data/](data/derived-data/): data produced by the scripts
- [outputs/](outputs/): tables and manuscript numbers
- [figures/](figures/): figures of the paper

## Installation

Open the .Rproj file in RStudio and install the dependencies:

r install.packages(“devtools”) devtools::install_deps(upgrade = “never”)

## Usage

Run the whole project with:

r source(“make.R”)

## Citation

Family G. (2026) Title of the height-comparison paper. In prep.
