# D-H RELATIONSHIP - adapted from Renato's exercise
# Five D-H models selected from Scaranello et al. (2012), Table 1.
# All ORIGINAL Excel column names are retained (new_DBH, H_Vertex_mean, Hmax, etc.).
# This is Analysis 2: it does NOT calculate AGB or compare Visual vs Vertex.
# Sampling design: randomly select up to 50 stratified trees per DBH class,
# then include ALL eligible tall_extra trees without resampling.
# All identified palms (Arecaceae) are excluded from ALL three sites.
# Save this .R file manually in: heights_comp/analyses/DH_relationship/
# Input files: assis_clean.xlsx, caetetus_clean.xlsx, carlosbothelos_clean.xlsx

library(readxl)
library(dplyr)

# --------------------------------------------------------------
# 1. PROJECT PATHS AND INPUT DATA
# --------------------------------------------------------------
# project_dir <- "C:/Users/Lucre/OneDrive/Desktop/FIELDWORKS/heights_comp"
project_dir <- here::here()
data_dir <- file.path(project_dir, "data", "derived-data")
out_dir  <- file.path(project_dir, "analyses", "DH_relationship")

# Create the output folder automatically if needed.
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Run all three sites. To run only one, for example: sites_to_run <- "assis"
sites_to_run <- c("assis", "caetetus", "carlosbothelos")
n_trees <- 200L               # target: up to 50 STRATIFIED trees per DBH size class
# ALL eligible tall_extra trees are included, without subsampling.
only_good_quality <- FALSE   # TRUE only for quality sensitivity analyses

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

  input_file <- file.path(data_dir, paste0(site, "_clean.xlsx"))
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

# Keep the Excel names exactly as they are: NO renaming to DBH, H or H_visual.
# Preserve the original 'stratum': those are field HEIGHT strata, not DBH classes.
eligible_trees <- raw_data %>%
  mutate(
    new_DBH = as.numeric(new_DBH),
    H_Vertex_mean = as.numeric(H_Vertex_mean)
  ) %>%
  filter(!is.na(new_DBH), new_DBH > 0,
         !is.na(H_Vertex_mean), H_Vertex_mean > 0)

# --------------------------------------------------------------
# 2. SUBSETTING BEFORE FITTING MODELS
#    Fixed DBH intervals, NOT height quantiles.
# --------------------------------------------------------------
if (site == "assis") {
  dbh_breaks <- c(-Inf, 8, 12, 20, Inf)
} else if (site %in% c("caetetus", "carlosbothelos")) {
  # Carlos Botelho: provisional same boundaries as Caetetus.
  dbh_breaks <- c(-Inf, 10, 20, 30, Inf)
} else {
  stop("Define fixed DBH size-class boundaries for this site first.")
}

# These limits are PROVISIONAL and should be agreed with Renato.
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
  labels = c("S1", "S2", "S3", "S4")
)

cat("\nSite:", site, "\n")
cat("DBH class boundaries:", paste(dbh_breaks, collapse = ", "), "\n")
cat("Available trees by sample_type and DBH class:\n")
print(table(eligible_trees$sample_type, eligible_trees$DBH_size_class))

# A. STRATIFIED: sample randomly up to 50 trees per class (50 = 200/4).
stratified_pool <- eligible_trees %>% filter(sample_type == "stratified")
tall_extra_trees <- eligible_trees %>% filter(sample_type == "tall_extra")
n_per_class <- as.integer(n_trees / 4)

set.seed(1)  # Reproducible random selection of stratified trees
sampled_stratified <- stratified_pool %>%
  group_by(DBH_size_class) %>%
  group_modify(~ slice_sample(.x, n = min(n_per_class, nrow(.x)))) %>%
  ungroup()

# B. TALL_EXTRA: add EVERY eligible extra, regardless of its DBH class.
# These trees do not count toward the 50-stratified-per-class limit.
sampled_trees <- bind_rows(sampled_stratified, tall_extra_trees)

stopifnot(
  nrow(sampled_stratified) <= n_trees,
  nrow(sampled_trees) == nrow(sampled_stratified) + nrow(tall_extra_trees),
  all(table(sampled_stratified$DBH_size_class) <= n_per_class)
)

cat("\nSelected trees by sample_type and DBH class:\n")
print(table(sampled_trees$sample_type, sampled_trees$DBH_size_class))
cat("Selected stratified:", nrow(sampled_stratified), "\n")
cat("Included tall_extra:", nrow(tall_extra_trees), "\n")
cat("Total trees used for model fitting:", nrow(sampled_trees), "\n")
if (nrow(sampled_trees) < 20L) {
  stop("Too few trees: reconsider class boundaries and sample size.")
}

# All outputs are saved under heights_comp/analyses/DH_relationship/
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

# --------------------------------------------------------------
# 3. FITTING THE FIVE CANDIDATE MODELS
#    Use ORIGINAL columns 'H_Vertex_mean' and 'new_DBH'.
# --------------------------------------------------------------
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
      control = nls.control(maxiter = 500, warnOnly = FALSE)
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
  start = list(a = 1.3 * max_vertex_height, b = 0.05, c = 1),
  lower = c(a = 0.0001, b = 0.0001, c = 0.0001)
)

mod_weibull <- safe_nls(
  "Weibull", H_Vertex_mean ~ a * (1 - exp(-b * new_DBH^c)),
  start = list(a = 1.3 * max_vertex_height, b = 0.05, c = 1),
  lower = c(a = 0.0001, b = 0.0001, c = 0.0001)
)

mod_monomolecular <- safe_nls(
  "Monomolecular", H_Vertex_mean ~ a * (1 - b * exp(-c * new_DBH)),
  start = list(a = 1.3 * max_vertex_height, b = 1, c = 0.05),
  lower = c(a = 0.0001, b = 0.0001, c = 0.0001)
)

models <- list(
  Logarithmic = mod_logarithmic,
  Hyperbolic_3 = mod_hyperbolic,
  Chapman_Richards = mod_chapman,
  Weibull = mod_weibull,
  Monomolecular = mod_monomolecular
)
models <- Filter(Negate(is.null), models)
if (length(models) < 2L) stop("Fewer than two models converged.")

# --------------------------------------------------------------
# 4. COMPARING THE FIT OF THE CANDIDATE MODELS (AIC)
# --------------------------------------------------------------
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

# --------------------------------------------------------------
# 5. PLOTTING THE CANDIDATE MODELS
# --------------------------------------------------------------
curve_data <- data.frame(
  new_DBH = seq(min(sampled_trees$new_DBH),
                max(sampled_trees$new_DBH), length.out = 300)
)
line_colors <- seq_along(models)

pdf(paste0(out_prefix, "_five_models.pdf"), width = 8, height = 6)
plot(H_Vertex_mean ~ new_DBH, data = sampled_trees,
     xlab = "DBH (cm)", ylab = "Vertex mean height (m)",
     main = paste("D-H models -", site), pch = 16)
for (i in seq_along(models)) {
  predictions <- tryCatch(
    predict(models[[i]], newdata = curve_data),
    error = function(e) rep(NA_real_, nrow(curve_data))
  )
  lines(curve_data$new_DBH, predictions, col = line_colors[i], lwd = 2)
}
legend("bottomright", legend = names(models), col = line_colors,
       lty = 1, lwd = 2, bty = "n", cex = 0.8)
dev.off()

# --------------------------------------------------------------
# 6. DESCRIBING THE BEST-SUPPORTED MODEL
# --------------------------------------------------------------
winner_name <- comparison$model[1]
winner_model <- models[[winner_name]]
cat("\nBest-supported model (lowest AIC):", winner_name, "\n")
print(summary(winner_model))
cat("\nEstimated parameters:\n")
print(coef(winner_model))
cat("\n95% confidence intervals (if estimable):\n")
print(tryCatch(confint(winner_model),
               error = function(e) paste("CI unavailable:", conditionMessage(e))))

pdf(paste0(out_prefix, "_residuals.pdf"), width = 8, height = 6)
plot(sampled_trees$new_DBH, residuals(winner_model),
     xlab = "DBH (cm)", ylab = "Observed - fitted height (m)", pch = 16,
     main = paste("Residuals -", winner_name, "-", site))
abline(h = 0, lty = 2)
dev.off()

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
# 6. This script does not calculate AGB (handled under Analysis 1).

  invisible(comparison)
}

# Each site is analysed independently; tables and figures have site-specific names.
results_by_site <- setNames(lapply(sites_to_run, run_site), sites_to_run)
cat("\nAll requested sites processed.\n")
