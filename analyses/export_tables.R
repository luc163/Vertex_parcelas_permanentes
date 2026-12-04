# 04_export_tables.R
# Export thesis tables in Word format

library(dplyr)
library(flextable)

# PROJECT PATHS

project_dir <- here::here()

project_dir <- here::here()

# INPUT DIRECTORIES

dh_dir <- file.path(
  project_dir, "outputs", "DH_relationship"
)

method_dir <- file.path(
  project_dir, "outputs", "method comparison"
)

agb_dir <- file.path(
  project_dir, "outputs", "AGB_method_comparison"
)

derived_dir <- file.path(
  project_dir, "data", "derived-data"
)

only_good_quality <- TRUE

out_dir <- file.path(
  project_dir, "outputs", "tables",
  if (only_good_quality) "Good_quality" else "All_straight"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sites <- c("assis", "caetetus", "carlosbothelos")

site_titles <- c(
  assis = "Savanna",
  caetetus = "Semideciduous",
  carlosbothelos = "Atlantic rainforest"
)

# Input file names

get_prefix <- function(site) {
  paste0(
    "DH_", site, "_stratified_plus_all_tall_extra",
    if (only_good_quality) "_good_quality" else ""
  )
}

# Read CSV files with either separator

read_output <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  
  header <- readLines(path, n = 1)
  
  if (grepl(";", header, fixed = TRUE)) {
    read.csv2(path, stringsAsFactors = FALSE)
  } else {
    read.csv(path, stringsAsFactors = FALSE)
  }
}

# COMMON TABLE STYLE

format_table <- function(data) {
  
  ft <- flextable(data)
  ft <- theme_booktabs(ft)
  ft <- font(ft, fontname = "Times New Roman", part = "all")
  ft <- fontsize(ft, size = 10, part = "all")
  ft <- bold(ft, part = "header")
  ft <- align(ft, align = "center", part = "all")
  ft <- colformat_double(ft, digits = 2, big.mark = "",
                         decimal.mark = ".")
  ft <- autofit(ft)
  
  return(ft)
}


# TABLE 1 - D-H CANDIDATE MODELS

model_table <- data.frame(
  Model = c(
    "Linear",
    "Logarithmic",
    "Hyperbolic",
    "Exponential",
    "Power",
    "Chapman-Richards",
    "Weibull",
    "Monomolecular"
  ),
  
  Equation = c(
    "H = a + bD",
    "H = a + b ln(D)",
    "H = aD / (b + D)",
    "H = exp(a + b / (D + 1))",
    "H = aD^b",
    "H = a(1 - exp(-bD))^c",
    "H = a(1 - exp(-bD^c))",
    "H = a(1 - b exp(-cD))"
  )
)

ft_models <- format_table(model_table)

ft_models <- align(
  ft_models, j = "Model", align = "left", part = "body"
)

save_as_docx(
  ft_models,
  path = file.path(out_dir, "Table_DH_models.docx")
)

# TABLE 2 - AIC COMPARISON

aic_table <- data.frame(
  model = c(
    "Linear",
    "Logarithmic",
    "Hyperbolic_3",
    "Exponential",
    "Power",
    "Chapman_Richards",
    "Weibull",
    "Monomolecular"
  )
)

for (site in sites) {
  
  site_aic <- read_output(
    file.path(dh_dir, paste0(get_prefix(site), "_AIC.csv"))
  )
  
  site_aic <- site_aic |>
    select(model, AIC)
  
  names(site_aic)[2] <- site_titles[[site]]
  
  aic_table <- left_join(
    aic_table, site_aic, by = "model"
  )
}

# Improve model names

aic_table$model <- gsub(
  "Hyperbolic_3", "Hyperbolic", aic_table$model
)

aic_table$model <- gsub(
  "_", "-", aic_table$model
)

names(aic_table)[1] <- "Model"

# Format table

ft_aic <- format_table(aic_table)

ft_aic <- align(
  ft_aic, j = "Model", align = "left", part = "body"
)

# Highlight the lowest AIC for each forest type

for (forest in unname(site_titles)) {
  
  values <- aic_table[[forest]]
  
  if (any(is.finite(values))) {
    
    best_row <- which(
      values == min(values, na.rm = TRUE)
    )
    
    ft_aic <- bold(
      ft_aic, i = best_row, j = forest,
      bold = TRUE, part = "body"
    )
  }
}

save_as_docx(
  ft_aic,
  path = file.path(out_dir, "Table_DH_AIC.docx")
)

# TABLE 3 - LIST OF TREES

tree_list <- lapply(sites, function(site) {
  
  trees <- read_output(
    file.path(
      dh_dir,
      paste0(get_prefix(site), "_subsample.csv")
    )
  )
  
  trees |>
    transmute(
      `Field code` = as.character(num_tag),
      `Scientific name` = scientificName,
      `Height stratum` = stratum,
      `Diameter stratum` = DBH_size_class,
      `Height quality` = height_quality,
      `DBH (cm)` = new_DBH,
      `Height (m)` = H_Vertex_mean,
      Forest = site_titles[[site]]
    )
})

tree_table <- bind_rows(tree_list)

# Format table

ft_trees <- format_table(tree_table)

# Scientific names in italics

ft_trees <- italic(
  ft_trees,
  j = "Scientific name",
  italic = TRUE,
  part = "body"
)

ft_trees <- align(
  ft_trees,
  j = "Scientific name",
  align = "left",
  part = "body"
)

ft_trees <- fontsize(
  ft_trees, size = 9, part = "all"
)

ft_trees <- autofit(ft_trees)

ft_trees <- fit_to_width(ft_trees, max_width = 9.5)

# Landscape page orientation

landscape_section <- officer::prop_section(
  page_size = officer::page_size(
    orient = "landscape"
  )
)

save_as_docx(
  ft_trees,
  path = file.path(out_dir, "Table_list_of_trees.docx"),
  pr_section = landscape_section
)

# TABLE 4 - HEIGHT STRATA

height_strata <- data.frame(
  Stratum = c("S1", "S2", "S3", "S4"),
  
  Savanna = c(
    "1.5-7.5",
    "7.5-10",
    "10-12.5",
    ">12.5"
  ),
  
  Semideciduous = c(
    "1.5-7.5",
    "7.5-12.5",
    "12.5-17.5",
    ">17.5"
  ),
  
  `Atlantic rainforest` = c(
    "1.5-7.5",
    "7.5-12.5",
    "12.5-17.5",
    ">17.5"
  ),
  
  check.names = FALSE
)

ft_height_strata <- format_table(height_strata)

save_as_docx(
  ft_height_strata,
  path = file.path(out_dir, "Table_height_strata.docx")
)

# TABLE 5 - DIAMETER STRATA

diameter_strata <- data.frame(
  Stratum = c("D1", "D2", "D3", "D4"),
  
  Savanna = c(
    "<10",
    "10-<20",
    "20-<30",
    ">=30"
  ),
  
  Semideciduous = c(
    "<10",
    "10-<30",
    "30-<50",
    ">=50"
  ),
  
  `Atlantic rainforest` = c(
    "<10",
    "10-<30",
    "30-<50",
    ">=50"
  ),
  
  check.names = FALSE
)

ft_diameter_strata <- format_table(diameter_strata)

save_as_docx(
  ft_diameter_strata,
  path = file.path(out_dir, "Table_diameter_strata.docx")
)

# TABLE 6 - HEIGHT METHOD COMPARISON

height_comparison_table <- bind_rows(
  lapply(sites, function(site) {
    
    results <- read_output(
      file.path(method_dir, paste0(site, "_summary.csv"))
    )
    
    results |>
      transmute(
        Site = site_titles[[site]],
        n = n,
        `Bias (m)` = bias,
        `MAE (m)` = MAE,
        `RMSE (m)` = RMSE,
        Test = paired_test,
        p = paired_test_p,
        `SMA slope` = SMA_slope,
        `SMA intercept` = SMA_intercept
      )
  })
)

ft_height_comparison <- format_table(height_comparison_table)

# Format p-values separately
ft_height_comparison <- colformat_double(
  ft_height_comparison,
  j = "p",
  digits = 3
)

ft_height_comparison <- compose(
  ft_height_comparison,
  j = "p",
  value = as_paragraph(
    ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  )
)

ft_height_comparison <- align(
  ft_height_comparison,
  j = c("Site", "Test"),
  align = "left", part = "body"
)

ft_height_comparison <- autofit(ft_height_comparison)

ft_height_comparison <- fit_to_width(
  ft_height_comparison, max_width = 9.5
)

save_as_docx(
  ft_height_comparison,
  path = file.path(out_dir, "Table_height_comparison.docx"),
  pr_section = landscape_section
)

# TABLE 7 - AGB METHOD COMPARISON

agb_comparison_table <- bind_rows(
  lapply(sites, function(site) {
    
    results <- read_output(
      file.path(
        agb_dir,
        paste0("AGB_method_comparison_", site, "_summary.csv")
      )
    )
    
    results |>
      transmute(
        Site = site_titles[[site]],
        Sample = sample_type,
        n = n_paired_heights,
        `n WD` = n_with_wood_density,
        `Mean Δ (%)` = mean_delta_AGB_pct,
        `Total visual (Mg)` = total_AGB_visual_Mg,
        `Total Vertex (Mg)` = total_AGB_vertex_Mg,
        `Total Δ (Mg)` = total_delta_Mg,
        `Total Δ (%)` = total_delta_pct
      )
  })
)

# Improve sample type labels

agb_comparison_table$Sample <- dplyr::recode(
  agb_comparison_table$Sample,
  "stratified" = "Stratified",
  "tall_extra" = "Tall extra"
)

# Format table

ft_agb_comparison <- format_table(agb_comparison_table)

ft_agb_comparison <- align(
  ft_agb_comparison,
  j = c("Site", "Sample"),
  align = "left", part = "body"
)

# Merge repeated site names

ft_agb_comparison <- merge_v(
  ft_agb_comparison, j = "Site"
)

ft_agb_comparison <- valign(
  ft_agb_comparison, valign = "center"
)

ft_agb_comparison <- autofit(ft_agb_comparison)

ft_agb_comparison <- fit_to_width(
  ft_agb_comparison, max_width = 9.5
)

save_as_docx(
  ft_agb_comparison,
  path = file.path(out_dir, "Table_AGB_comparison.docx"),
  pr_section = landscape_section
)


cat("\nAll tables saved in:", out_dir, "\n")