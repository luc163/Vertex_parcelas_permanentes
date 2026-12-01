#' heightscomp: A Research Compendium
#' 
#' @description 
#' Runs the full workflow of the paper "Title of the height-comparison paper":
#' data cleaning (01), analyses (02), figures (03) and manuscript
#' numbers (04).
#' 
#' @author Given Family \email{name@institution.edu}
#' 
#' @date 2026/11/03



## Install Dependencies (listed in DESCRIPTION) ----

devtools::install_deps(upgrade = "never")


## Load Project Addins (R Functions and Packages) ----

devtools::load_all(here::here())


## Run Project ----

source(here::here("analyses", "01_prepare_data.R"))
source(here::here("analyses", "02_height_comparison.R"))
source(here::here("analyses", "AGB_method_comparison.R")) 
source(here::here("analyses", "DH_Scaranello_3sites_no_palms.R"))
