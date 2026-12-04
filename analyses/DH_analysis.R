# D-H RELATIONSHIP 
# Five D-H models selected from Scaranello et al. (2012), Table 1.
# Sampling design: randomly select up to 50 stratified trees per DBH class,
# then include ALL eligible tall_extra trees without resampling.
# All identified palms (Arecaceae) are excluded from ALL three sites.
# Save this .R file manually in: heights_comp/analyses/DH_relationship/
# Input files: assis_clean.xlsx, caetetus_clean.xlsx, carlosbothelos_clean.xlsx

library(readxl)
library(dplyr)
library(nls.multstart)

# 1. PROJECT PATHS AND INPUT DATA
# --------------------------------------------------------------
# project_dir <- "C:/Users/Lucre/OneDrive/Desktop/FIELDWORKS/heights_comp"
project_dir <- here::here()
data_dir <- file.path(project_dir, "data", "derived-data")
out_dir  <- file.path(project_dir, "outputs", "DH_relationship")

# Create the output folder automatically if needed.
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Run all three sites. To run only one, for example: sites_to_run <- "assis"
sites_to_run <- c("assis", "caetetus", "carlosbothelos")
            
# ALL eligible tall_extra trees are included, without subsampling.
only_good_quality <- FALSE# TRUE only for quality sensitivity 

site_titles <- c(
  assis = "Savanna forest",
  caetetus = "Semideciduous forest",
  carlosbothelos = "Atlantic rainforest"
)

dh_x_max <- 150
dh_y_max <- 40
# Identified palm genera (family Arecaceae); identification by genus, not species.
# Also detects records explicitly labelled Arecaceae/Palmae/palm.
palm_genera <- c(
  "Acrocomia", "Allagoptera", "Astrocaryum", "Attalea", "Bactris", "Butia",
  "Ceroxylon", "Cocos", "Copernicia", "Desmoncus", "Euterpe", "Geonoma",
  "Iriartea", "Mauritia", "Mauritiella", "Oenocarpus", "Phoenix",
  "Roystonea", "Socratea", "Syagrus", "Trithrinax", "Wettinia"
)

is_palm_record <- function(data) {
  scientific_names <- tolower(trimws(ifelse(
    is.na(data$scientificName), "", as.character(data$scientificName)
  )))
  genus <- sub("[[:space:]].*$", "", scientific_names)
  flagged <- genus %in% tolower(palm_genera) |
    grepl("arecaceae|palmae|palmeira|palm", scientific_names)
  if ("family" %in% names(data)) {
    family_names <- tolower(trimws(ifelse(
      is.na(data$family), "", as.character(data$family)
    )))
    flagged <- flagged | family_names %in% c("arecaceae", "palmae")
  }
  flagged
}

run_site <- function(site) {
  cat("\n========================================\n")
  cat("D-H analysis: ", site, "\n", sep = "")
  cat("========================================\n")

  input_file <- file.path(
    data_dir,
    if (site == "assis") "assis_reclassified.xlsx"
    else paste0(site, "_clean.xlsx")
  )
if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

raw_data <- read_excel(input_file)
required_columns <- c("num_tag", "scientificName", "sample_type",
                      "stratum", "new_DBH", "H_Vertex_mean", "height_quality")
missing_columns <- setdiff(required_columns, names(raw_data))
if (length(missing_columns) > 0) {
  stop("Missing columns in the Excel file: ", paste(missing_columns, collapse = ", "))
}

# Remove palms before diameter stratification and model fitting.
# Export an exclusion audit so removed records can be checked by site.
palm_flag <- is_palm_record(raw_data)
excluded_palms <- raw_data[palm_flag, , drop = FALSE]
write.csv(excluded_palms,
          file.path(out_dir, paste0("DH_", site, "_excluded_palms.csv")),
          row.names = FALSE, na = "")
cat("Palms excluded:", nrow(excluded_palms), "\n")
if (nrow(excluded_palms) > 0) {
  print(table(excluded_palms$scientificName))
}
raw_data <- raw_data[!palm_flag, , drop = FALSE]

# Preserve the original 'stratum': those are field HEIGHT strata, not DBH classes.
eligible_trees <- raw_data %>%
  mutate(
    new_DBH = as.numeric(new_DBH),
    H_Vertex_mean = as.numeric(H_Vertex_mean)
  ) %>%
  filter(!is.na(new_DBH), new_DBH > 0,
         !is.na(H_Vertex_mean), H_Vertex_mean > 0,
         stem_form == "straight")

# 2. SUBSETTING BEFORE FITTING MODELS
# DBH quartiles
if (site == "assis") {
  dbh_breaks <- c(-Inf, 10, 20, 30, Inf)
  
} else if (site == "caetetus") {
  dbh_breaks <- c(-Inf, 10, 30, 50, Inf)
  
} else if (site == "carlosbothelos") {
  dbh_breaks <- c(-Inf, 10, 30, 50, Inf)
  
} else {
  stop("Define fixed DBH size-class boundaries for this site first.")
}

# These limits are PROVISIONAL
# Scaranello et al. used other DBH size-class boundaries.
eligible_trees <- eligible_trees %>%
  filter(sample_type %in% c("stratified", "tall_extra"))
if (only_good_quality) {
  eligible_trees <- eligible_trees %>% filter(height_quality == "good")
}

# NEW derived column: DBH_size_class. The original 'stratum' is unchanged.
eligible_trees$DBH_size_class <- cut(
  eligible_trees$new_DBH,
  breaks = dbh_breaks,
  right = FALSE,
  include.lowest = TRUE,
  labels = c("D1", "D2", "D3", "D4")
)

cat("\nSite:", site, "\n")
cat("DBH class boundaries:", paste(dbh_breaks, collapse = ", "), "\n")
cat("Available trees by sample_type and DBH class:\n")
print(table(eligible_trees$sample_type, eligible_trees$DBH_size_class))

# Include all eligible straight trees
sampled_stratified <- eligible_trees |>
  filter(sample_type == "stratified")

tall_extra_trees <- eligible_trees |>
  filter(sample_type == "tall_extra")

sampled_trees <- bind_rows(
  sampled_stratified,
  tall_extra_trees
)

cat("\nSelected trees by sample_type and DBH class:\n")
print(table(sampled_trees$sample_type, sampled_trees$DBH_size_class))
cat("Selected stratified:", nrow(sampled_stratified), "\n")
cat("Included tall_extra:", nrow(tall_extra_trees), "\n")
cat("Total trees used for model fitting:", nrow(sampled_trees), "\n")
if (nrow(sampled_trees) < 20L) {
  stop("Too few trees: reconsider class boundaries and sample size.")
}

# All outputs are saved under heights_comp/outputs/DH_relationship/
out_prefix <- file.path(
  out_dir,
  paste0("DH_", site, "_stratified_plus_all_tall_extra",
         if (only_good_quality) "_good_quality" else "")
)

write.csv(sampled_trees, paste0(out_prefix, "_subsample.csv"), row.names = FALSE)

class_counts <- as.data.frame(
  table(sampled_trees$sample_type, sampled_trees$DBH_size_class),
  stringsAsFactors = FALSE
)
names(class_counts) <- c("sample_type", "DBH_size_class", "n_trees")
write.csv(class_counts, paste0(out_prefix, "_class_counts.csv"), row.names = FALSE)

# 3. FITTING THE FIVE CANDIDATE MODELS
max_vertex_height <- max(sampled_trees$H_Vertex_mean)

# Nonlinear fits can fail. Report failed fits without stopping every model.
safe_nls <- function(model_name, formula, start, lower) {
  tryCatch(
    nls(
      formula,
      data = sampled_trees,
      start = start,
      algorithm = "port",
      lower = lower,
      control = nls.control(maxiter = 2000, warnOnly = FALSE)
    ),
    error = function(e) {
      message(model_name, " did not converge: ", conditionMessage(e))
      NULL
    }
  )
}

mod_logarithmic <- lm(H_Vertex_mean ~ log(new_DBH), data = sampled_trees)

mod_hyperbolic <- safe_nls(
  "Hyperbolic_3", H_Vertex_mean ~ a * new_DBH / (b + new_DBH),
  start = list(a = 1.3 * max_vertex_height, b = 10),
  lower = c(a = 0.0001, b = 0.0001)
)

mod_chapman <- safe_nls(
  "Chapman_Richards", H_Vertex_mean ~ a * (1 - exp(-b * new_DBH))^c,
  start = list(a = 13 * max_vertex_height, b = 0.001, c = 0.5),
  lower = c(a = 0.1, b = 0.0001, c = 0.0001)
)

set.seed(123)

mod_weibull <- nls_multstart(
  H_Vertex_mean ~ a * (1 - exp(-b * new_DBH^c)),
  data = sampled_trees,
  iter = 1000,
  start_lower = c(a = 10, b = 0.0001, c = 0.1),
  start_upper = c(a = 500, b = 0.5, c = 2),
  lower = c(a = 0.1, b = 0.0001, c = 0.0001),
  supp_errors = "Y",
  convergence_count = FALSE
)

mod_monomolecular <- safe_nls(
  "Monomolecular", H_Vertex_mean ~ a * (1 - b * exp(-c * new_DBH)),
  start = list(a = 1.3 * max_vertex_height, b = 1, c = 0.05),
  lower = c(a = 0.0001, b = 0.0001, c = 0.0001)
)

mod_linear <- lm(
  H_Vertex_mean ~ new_DBH,
  data = sampled_trees
)


mod_exponential <- nls_multstart(
  H_Vertex_mean ~ exp(a + b / (new_DBH + 1)),
  data = sampled_trees,
  iter = 1000,
  start_lower = c(a = 2, b = -30),
  start_upper = c(a = 5, b = -0.1),
  supp_errors = "Y",
  convergence_count = FALSE
)


mod_power <- nls_multstart(
  H_Vertex_mean ~ a * new_DBH^b,
  data = sampled_trees,
  iter = 1000,
  start_lower = c(a = 0.1, b = 0.1),
  start_upper = c(a = 15, b = 2),
  lower = c(a = 0.0001, b = 0.0001),
  supp_errors = "Y",
  convergence_count = FALSE
)
models <- list(
  Logarithmic = mod_logarithmic,
  Hyperbolic_3 = mod_hyperbolic,
  Chapman_Richards = mod_chapman,
  Weibull = mod_weibull,
  Monomolecular = mod_monomolecular,
  Linear = mod_linear,
  Exponential = mod_exponential,
  Power = mod_power
)
models <- Filter(Negate(is.null), models)
if (length(models) < 2L) stop("Fewer than two models converged.")

# 4. COMPARING THE FIT OF THE CANDIDATE MODELS (AIC)
comparison <- data.frame(
  model = names(models),
  AIC = vapply(models, AIC, numeric(1)),
  row.names = NULL
)

comparison <- comparison[order(comparison$AIC), ]
comparison$delta_AIC <- comparison$AIC - min(comparison$AIC)
comparison$n <- nrow(sampled_trees)
print(comparison, row.names = FALSE)
write.csv(comparison, paste0(out_prefix, "_AIC.csv"), row.names = FALSE)


# 4b. CHECKING OUTLIERS IN ALL D-H MODELS

DH_residuals <- purrr::imap_dfr(models, function(mod, model_name) {
  
  sampled_trees %>%
    mutate(
      model = model_name,
      H_predicted = predict(mod, newdata = sampled_trees),
      residual = H_Vertex_mean - H_predicted
    )
})

DH_outliers <- DH_residuals %>%
  group_by(model) %>%
  mutate(
    Q1 = quantile(residual, 0.25, na.rm = TRUE),
    Q3 = quantile(residual, 0.75, na.rm = TRUE),
    IQR = Q3 - Q1
  ) %>%
  filter(
    residual < Q1 - 1.5 * IQR |
      residual > Q3 + 1.5 * IQR
  ) %>%
  ungroup() %>%
  arrange(desc(abs(residual)))

write.csv(
  DH_outliers,
  paste0(out_prefix, "_outliers.csv"),
  row.names = FALSE
)
# 5. PLOTTING THE CANDIDATE MODELS
# Select models with delta AIC < log(8)
selected_models <- models[
  comparison$model[comparison$delta_AIC < log(8)]
]
curve_data <- data.frame(
  new_DBH = seq(min(sampled_trees$new_DBH),
                max(sampled_trees$new_DBH), length.out = 300)
)
line_colors <- seq_along(selected_models)

png(paste0(out_prefix, "_selected_models.png"),width = 2400, height = 1800, res = 300) 
plot(H_Vertex_mean ~ new_DBH, data = sampled_trees,
     xlab = "DBH (cm)",
     ylab = "Vertex mean height (m)",
     main = paste("D-H models -", site_titles[[site]]),
     pch = 16,
     xlim = c(0, if (site == "assis") 60 else dh_x_max),
     ylim = c(0, dh_y_max))
for (i in seq_along(selected_models)) {
  predictions <- tryCatch(
    predict(selected_models[[i]], newdata = curve_data),
    error = function(e) rep(NA_real_, nrow(curve_data))
  )
  lines(curve_data$new_DBH, predictions, col = line_colors[i], lwd = 2)
}
legend("bottomright", legend = names(selected_models), col = line_colors,
       lty = 1, lwd = 2, bty = "n", cex = 0.8)
dev.off()

# 6. DESCRIBING THE SUPPORTED MODELS

for (model_name in names(selected_models)) {
  
  model <- selected_models[[model_name]]
  
  cat("\nSupported model:", model_name, "\n")
  
  print(summary(model))
  
  cat("\nEstimated parameters:\n")
  print(coef(model))
  
  cat("\n95% confidence intervals (if estimable):\n")
  print(tryCatch(confint(model),
                 error = function(e)
                   paste("CI unavailable:", conditionMessage(e))))
  png(paste0(out_prefix, "_residuals_", model_name, ".png"),
      width = 2400, height = 1800, res = 300)
  
  plot(
    sampled_trees$new_DBH, residuals(model),
    xlab = "DBH (cm)",
    ylab = "Observed - fitted height (m)",
    pch = 16,
    main = paste("Residuals -", model_name, "-", site_titles[[site]])
  )
  
  abline(h = 0, lty = 2)


dev.off()}

cat("\nOutputs saved in: ", out_dir, "\n", sep = "")

# IMPORTANT LIMITATIONS:
# 1. Trees were originally selected using HEIGHT strata in the field.
#    DBH subsampling among those trees does not undo the original selection bias.
# 2. Tall_extra trees were deliberately selected and all are included here.
#    Their inclusion may affect fitted curves and must be disclosed in the thesis.
# 3. AIC comparisons are meaningful only within the same site/subsample.
# 4. The boundaries for DBH_size_class are provisional and require approval.
# 5. For unidentified taxa (e.g. "Indet. sp."), palm status cannot be verified
#    without a family or other taxonomic identification.

  invisible(comparison)
}

# Each site is analysed independently; tables and figures have site-specific names.
results_by_site <- setNames(lapply(sites_to_run, run_site), sites_to_run)
cat("\nAll requested sites processed.\n")
