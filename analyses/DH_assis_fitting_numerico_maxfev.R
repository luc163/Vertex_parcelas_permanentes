# ASSIS - numerical fitting diagnostics for D-H models (NO cross-validation)
# UPDATE: explicitly increase maxfev to 10000 for numerical diagnostic.
# This does NOT guarantee identifiable parameters or convergence.
# Purpose: diagnose convergence and parameter identification for Weibull and
# Chapman-Richards on exactly the same reference subsample as the main script.
# The original column names (new_DBH, H_Vertex_mean, sample_type) are retained.
# Main site analyses and their saved results are NOT overwritten.
#
# Required packages (install once if necessary):
# install.packages(c("readxl", "dplyr", "minpack.lm"))

library(readxl)
library(dplyr)
library(minpack.lm)

project_dir <- "C:/Users/Lucre/OneDrive/Desktop/FIELDWORKS/heights_comp"
data_dir <- file.path(project_dir, "data", "derived-data")
out_dir <- file.path(project_dir, "analyses", "DH_relationship", "assis_fitting_diagnostics")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Match the Assis configuration in DH_Scaranello_repeated_subsamples_200.R.
# Fixed DBH classes: S1 < 8, S2 [8,12), S3 [12,20), S4 >= 20 cm.
# 50 random stratified per class (if available), plus ALL eligible tall_extra.
# Exclude identifiable palms before sampling.
raw_data <- read_excel(file.path(data_dir, "assis_clean.xlsx"))
required <- c("scientificName", "sample_type", "new_DBH", "H_Vertex_mean")
missing_columns <- setdiff(required, names(raw_data))
if (length(missing_columns)) {
  stop("Required column(s) missing: ", paste(missing_columns, collapse = ", "))
}

palm_genera <- c(
  "Acrocomia", "Allagoptera", "Astrocaryum", "Attalea", "Bactris", "Butia",
  "Ceroxylon", "Cocos", "Copernicia", "Desmoncus", "Euterpe", "Geonoma",
  "Iriartea", "Mauritia", "Mauritiella", "Oenocarpus", "Phoenix",
  "Roystonea", "Socratea", "Syagrus", "Trithrinax", "Wettinia"
)
is_palm_record <- function(data) {
  scientific_names <- tolower(trimws(ifelse(is.na(data$scientificName),
                                           "", as.character(data$scientificName))))
  genus <- sub("[[:space:]].*$", "", scientific_names)
  flag <- genus %in% tolower(palm_genera) |
    grepl("arecaceae|palmae|palmeira|palm", scientific_names)
  if ("family" %in% names(data)) {
    family_names <- tolower(trimws(ifelse(is.na(data$family),
                                             "", as.character(data$family))))
    flag <- flag | family_names %in% c("arecaceae", "palmae")
  }
  flag
}

eligible_trees <- raw_data[!is_palm_record(raw_data), , drop = FALSE] %>%
  mutate(new_DBH = as.numeric(new_DBH),
         H_Vertex_mean = as.numeric(H_Vertex_mean)) %>%
  filter(is.finite(new_DBH), new_DBH > 0,
         is.finite(H_Vertex_mean), H_Vertex_mean > 0,
         sample_type %in% c("stratified", "tall_extra"))

eligible_trees$DBH_size_class <- cut(
  eligible_trees$new_DBH, breaks = c(-Inf, 8, 12, 20, Inf),
  right = FALSE, include.lowest = TRUE, labels = c("S1", "S2", "S3", "S4")
)
stratified_pool <- eligible_trees %>% filter(sample_type == "stratified")
tall_extra_trees <- eligible_trees %>% filter(sample_type == "tall_extra")

# Replicate 1, using the SAME sampler and seed as the repeated-subsampling script.
set.seed(1)
class_indices <- split(seq_len(nrow(stratified_pool)),
                       stratified_pool$DBH_size_class, drop = TRUE)
selected_indices <- unlist(lapply(class_indices, function(ids) {
  ids[sample.int(length(ids), size = min(50L, length(ids)), replace = FALSE)]
}), use.names = FALSE)
sampled_stratified <- stratified_pool[selected_indices, , drop = FALSE]
sampled_trees <- bind_rows(sampled_stratified, tall_extra_trees)
stopifnot(nrow(sampled_trees) == nrow(sampled_stratified) + nrow(tall_extra_trees))
write.csv(sampled_trees, file.path(out_dir, "assis_reference_sample.csv"),
          row.names = FALSE)

max_height <- max(sampled_trees$H_Vertex_mean)
median_dbh <- median(sampled_trees$new_DBH)

# We systematically vary starting values (not the mathematical equations).
# NO upper limit on the asymptotic height a is imposed: implausibly high values
# are flagged as a DIAGNOSTIC rather than forced to a chosen threshold.
a_starts <- max_height * c(1.1, 1.5, 2.5, 4)
weibull_grid <- expand.grid(
  a0 = a_starts,
  c0 = c(0.4, 0.7, 1, 1.5, 2),
  rate_factor = c(0.4, 1, 2)
)
weibull_grid$b0 <- log(2) * weibull_grid$rate_factor /
  (median_dbh^weibull_grid$c0)

chapman_grid <- expand.grid(
  a0 = a_starts,
  b0 = c(0.015, 0.04, 0.10, 0.20),
  c0 = c(0.5, 1, 2, 4)
)

fit_grid <- function(model_name, formula, grid) {
  rows <- vector("list", nrow(grid))
  fits <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    st <- list(a = grid$a0[i], b = grid$b0[i], c = grid$c0[i])
    obj <- tryCatch(
      suppressWarnings(minpack.lm::nlsLM(
        formula, data = sampled_trees, start = st,
        lower = c(a = 1e-6, b = 1e-9, c = 1e-6),
        control = minpack.lm::nls.lm.control(maxiter = 800, maxfev = 10000)
      )),
      error = function(e) e
    )
    converged <- !inherits(obj, "error") && isTRUE(obj$convInfo$isConv)
    message <- if (inherits(obj, "error")) conditionMessage(obj) else
      if (!converged) as.character(obj$convInfo$stopMessage) else "converged"
    cf <- if (converged) coef(obj) else c(a = NA_real_, b = NA_real_, c = NA_real_)
    aic <- if (converged) as.numeric(AIC(obj)) else NA_real_
    rss <- if (converged) sum(residuals(obj)^2) else NA_real_
    rows[[i]] <- data.frame(
      model = model_name, start_id = i,
      start_a = st$a, start_b = st$b, start_c = st$c,
      converged = converged, AIC = aic, RSS = rss,
      a = unname(cf["a"]), b = unname(cf["b"]), c = unname(cf["c"]),
      a_over_observed_max = unname(cf["a"] / max_height),
      message = message, stringsAsFactors = FALSE
    )
    if (converged && is.finite(aic)) fits[[i]] <- obj
  }
  table <- do.call(rbind, rows)
  write.csv(table, file.path(out_dir,
                            paste0("assis_", model_name, "_all_starts.csv")),
            row.names = FALSE)
  valid <- which(vapply(fits, function(x) !is.null(x), logical(1)))
  if (!length(valid)) return(list(best = NULL, table = table))
  best_index <- valid[which.min(table$RSS[valid])]
  list(best = fits[[best_index]], table = table)
}

weibull <- fit_grid(
  "Weibull",
  H_Vertex_mean ~ a * (1 - exp(-b * new_DBH^c)),
  weibull_grid
)
chapman <- fit_grid(
  "Chapman_Richards",
  H_Vertex_mean ~ a * (1 - exp(-b * new_DBH))^c,
  chapman_grid
)

# Reference models for comparison on the EXACT SAME 232-tree sample.
fit_once <- function(formula, start, lower) {
  tryCatch(
    minpack.lm::nlsLM(
      formula, data = sampled_trees,
      start = start, lower = lower,
      control = minpack.lm::nls.lm.control(maxiter = 800, maxfev = 10000)
    ),
    error = function(e) NULL
  )
}
models <- list(
  Logarithmic = lm(H_Vertex_mean ~ log(new_DBH), data = sampled_trees),
  Hyperbolic_3 = fit_once(
    H_Vertex_mean ~ a * new_DBH / (b + new_DBH),
    start = list(a = 1.3 * max_height, b = 10),
    lower = c(a = 1e-6, b = 1e-6)
  ),
  Chapman_Richards = chapman$best,
  Weibull = weibull$best,
  Monomolecular = fit_once(
    H_Vertex_mean ~ a * (1 - b * exp(-c * new_DBH)),
    start = list(a = 1.3 * max_height, b = 1, c = 0.05),
    lower = c(a = 1e-6, b = 1e-6, c = 1e-9)
  )
)

comparison <- do.call(rbind, lapply(names(models), function(nm) {
  obj <- models[[nm]]
  valid <- !is.null(obj) && (inherits(obj, "lm") || isTRUE(obj$convInfo$isConv))
  cf <- if (valid) coef(obj) else NULL
  data.frame(
    model = nm, converged = valid,
    AIC = if (valid) as.numeric(AIC(obj)) else NA_real_,
    RSS = if (valid) sum(residuals(obj)^2) else NA_real_,
    a = if (valid && "a" %in% names(cf)) unname(cf["a"]) else NA_real_,
    b = if (valid && "b" %in% names(cf)) unname(cf["b"]) else NA_real_,
    c = if (valid && "c" %in% names(cf)) unname(cf["c"]) else NA_real_
  )
}))
if (any(comparison$converged)) {
  comparison$delta_AIC <- comparison$AIC - min(comparison$AIC, na.rm = TRUE)
} else {
  comparison$delta_AIC <- NA_real_
}
comparison <- comparison[order(comparison$AIC, na.last = TRUE), ]
write.csv(comparison, file.path(out_dir, "assis_reference_AIC_diagnostics.csv"),
          row.names = FALSE)

# Summaries of multistart behavior. "high_a" is only a warning criterion.
summary_by_model <- do.call(rbind, lapply(list(weibull = weibull, chapman = chapman),
                                      function(result) {
  t <- result$table
  ok <- t[t$converged & is.finite(t$AIC), , drop = FALSE]
  if (!nrow(ok)) return(data.frame(
    n_starts = nrow(t), n_converged = 0L,
    best_AIC = NA_real_, best_a = NA_real_,
    n_near_best = 0L, min_near_best_a = NA_real_, max_near_best_a = NA_real_,
    pct_high_a = NA_real_
  ))
  best_aic <- min(ok$AIC)
  # AIC within 0.1 of the best: a diagnostic, not a formal selection cutoff.
  near <- ok[ok$AIC - best_aic < 0.1, , drop = FALSE]
  data.frame(
    n_starts = nrow(t), n_converged = nrow(ok),
    best_AIC = best_aic, best_a = ok$a[which.min(ok$AIC)],
    n_near_best = nrow(near),
    min_near_best_a = min(near$a), max_near_best_a = max(near$a),
    pct_high_a = 100 * mean(ok$a > 3 * max_height)
  )
}))
summary_by_model$model <- c("Weibull", "Chapman_Richards")
summary_by_model <- summary_by_model[, c("model", setdiff(names(summary_by_model), "model"))]
write.csv(summary_by_model,
          file.path(out_dir, "assis_multistart_summary.csv"), row.names = FALSE)

# Figure 1: models on reference sample, retaining stratified/tall_extra identity.
pdf(file.path(out_dir, "assis_reference_five_models.pdf"), width = 8, height = 6)
plot(H_Vertex_mean ~ new_DBH, data = sampled_trees,
     pch = 16, cex = 0.7,
     col = ifelse(sampled_trees$sample_type == "tall_extra", "tomato3", "grey30"),
     xlab = "DBH (cm)", ylab = "Mean Vertex height (m)",
     main = "Assis: D-H model fits (same reference subsample)")
new_data <- data.frame(new_DBH = seq(min(sampled_trees$new_DBH),
                                    max(sampled_trees$new_DBH), length.out = 300))
colors <- c(Logarithmic = "darkorange3", Hyperbolic_3 = "royalblue3",
            Chapman_Richards = "darkgreen", Weibull = "purple3",
            Monomolecular = "firebrick3")
for (nm in names(models)) {
  if (is.null(models[[nm]])) next
  if (!inherits(models[[nm]], "lm") && !isTRUE(models[[nm]]$convInfo$isConv)) next
  yhat <- tryCatch(predict(models[[nm]], newdata = new_data),
                   error = function(e) rep(NA_real_, nrow(new_data)))
  if (all(is.finite(yhat))) lines(new_data$new_DBH, yhat, col = colors[[nm]], lwd = 2)
}
legend("bottomright", legend = names(models)[!vapply(models, is.null, logical(1))],
       col = colors[names(models)[!vapply(models, is.null, logical(1))]],
       lty = 1, lwd = 2, bty = "n", cex = 0.72)
legend("topleft", legend = c("stratified", "tall_extra"), pch = 16,
       col = c("grey30", "tomato3"), bty = "n", cex = 0.75)
dev.off()

# Figure 2: Asymptote a versus AIC difference across converged starting values.
pdf(file.path(out_dir, "assis_asymptote_diagnostics.pdf"), width = 9, height = 4.8)
par(mfrow = c(1, 2), mar = c(4.5, 4.8, 3, 1))
for (obj in list(weibull, chapman)) {
  t <- obj$table
  t <- t[t$converged & is.finite(t$AIC) & is.finite(t$a), , drop = FALSE]
  nm <- if (nrow(t)) unique(t$model) else "No converged fits"
  if (nrow(t)) {
    plot(t$a, t$AIC - min(t$AIC), pch = 16, cex = 0.65,
         xlab = "Estimated asymptote a (m)", ylab = "Delta AIC vs best start",
         main = nm, log = "x")
    abline(v = 3 * max_height, col = "red", lty = 2)
  } else {
    plot.new(); title(nm)
  }
}
dev.off()

cat("\nAssis reference sample: ", nrow(sampled_stratified), " stratified + ",
    nrow(tall_extra_trees), " tall_extra = ", nrow(sampled_trees), " trees\n", sep = "")
cat("\nMultistart fitting summary:\n")
print(summary_by_model, row.names = FALSE)
cat("\nAll five candidate models on the same sample:\n")
print(comparison, row.names = FALSE)
cat("\nSaved diagnostic output in:\n", out_dir, "\n")
cat("Interpretation: convergence != reliable parameters. Inspect the range of a\n",
    "among near-equal AIC fits; do not enforce an arbitrary upper bound on a.\n", sep = "")
