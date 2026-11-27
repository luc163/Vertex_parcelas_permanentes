# D-H relationship | 3 sites | 200 repeated DBH-stratified subsamples
# Keep ORIGINAL dataset columns: new_DBH, H_Vertex_mean, Hmax, sample_type, stratum.
# Each replicate: randomly sample up to 50 stratified per DBH class (no replacement),
# then ADD ALL eligible tall_extra. Same tall_extra remain in every replicate.
# Identifiable palms excluded from all 3 sites. Analyses run separately by site.
# IMPORTANT: this is a subsampling STABILITY analysis, NOT cross-validation.

library(readxl)
library(dplyr)
if (!requireNamespace("minpack.lm", quietly = TRUE)) {
  stop("Please install minpack.lm once: install.packages('minpack.lm')")
}

project_dir <- "C:/Users/Lucre/OneDrive/Desktop/FIELDWORKS/heights_comp"
data_dir <- file.path(project_dir, "data", "derived-data")
out_dir <- file.path(project_dir, "analyses", "DH_relationship",
                     "repeated_subsampling")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sites_to_run <- c("assis", "caetetus", "carlosbothelos")
n_replicates <- 200L         # recommended starting point: 200 repeated subsamples
n_per_class <- 50L          # up to 50 STRATIFIED trees in each fixed DBH class
only_good_quality <- FALSE  # use TRUE only for a separate sensitivity analysis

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

# Minimize least-squares objective with Levenberg-Marquardt; report fit failures.
fit_nlsLM <- function(formula, data, start, lower) {
  fit <- tryCatch(
    suppressWarnings(minpack.lm::nlsLM(
      formula, data = data, start = start, lower = lower,
      control = minpack.lm::nls.lm.control(maxiter = 250)
    )),
    error = function(e) NULL
  )
  if (is.null(fit) || !isTRUE(fit$convInfo$isConv)) return(NULL)
  fit
}

# Multiple starting combinations for the SAME Weibull equation as Scaranello:
# H_Vertex_mean = a * (1 - exp(-b * new_DBH^c)).
fit_weibull_multistart <- function(data) {
  max_height <- max(data$H_Vertex_mean)
  median_dbh <- median(data$new_DBH)
  starts <- expand.grid(c0 = c(0.5, 1, 1.5), rate_factor = c(0.5, 2))
  candidates <- list()

  for (j in seq_len(nrow(starts))) {
    c0 <- starts$c0[j]
    b0 <- (log(2) / median_dbh^c0) * starts$rate_factor[j]
    candidate <- fit_nlsLM(
      H_Vertex_mean ~ a * (1 - exp(-b * new_DBH^c)), data,
      start = list(a = 1.3 * max_height, b = b0, c = c0),
      lower = c(a = 1e-6, b = 1e-9, c = 1e-6)
    )
    if (!is.null(candidate)) {
      rss <- sum(residuals(candidate)^2)
      if (is.finite(rss)) candidates[[length(candidates) + 1L]] <- candidate
    }
  }

  if (!length(candidates)) return(NULL)
  rss_values <- vapply(candidates, function(m) sum(residuals(m)^2), numeric(1))
  candidates[[which.min(rss_values)]]
}

fit_five_models <- function(data) {
  max_height <- max(data$H_Vertex_mean)
  list(
    Logarithmic = lm(H_Vertex_mean ~ log(new_DBH), data = data),
    Hyperbolic_3 = fit_nlsLM(
      H_Vertex_mean ~ a * new_DBH / (b + new_DBH), data,
      start = list(a = 1.3 * max_height, b = 10),
      lower = c(a = 1e-6, b = 1e-6)
    ),
    Chapman_Richards = fit_nlsLM(
      H_Vertex_mean ~ a * (1 - exp(-b * new_DBH))^c, data,
      start = list(a = 1.3 * max_height, b = 0.05, c = 1),
      lower = c(a = 1e-6, b = 1e-9, c = 1e-6)
    ),
    Weibull = fit_weibull_multistart(data),
    Monomolecular = fit_nlsLM(
      H_Vertex_mean ~ a * (1 - b * exp(-c * new_DBH)), data,
      start = list(a = 1.3 * max_height, b = 1, c = 0.05),
      lower = c(a = 1e-6, b = 1e-6, c = 1e-9)
    )
  )
}

# Each replicate draws a NEW subset of stratified trees.
# sample.int() is used to handle even classes with a single available tree.
draw_replicate <- function(stratified_pool, tall_extra_trees) {
  class_indices <- split(seq_len(nrow(stratified_pool)),
                         stratified_pool$DBH_size_class, drop = TRUE)
  selected_indices <- unlist(lapply(class_indices, function(ids) {
    ids[sample.int(length(ids), size = min(n_per_class, length(ids)),
                   replace = FALSE)]
  }), use.names = FALSE)
  sampled_stratified <- stratified_pool[selected_indices, , drop = FALSE]
  sampled_trees <- dplyr::bind_rows(sampled_stratified, tall_extra_trees)
  stopifnot(nrow(sampled_trees) == nrow(sampled_stratified) +
              nrow(tall_extra_trees))
  list(stratified = sampled_stratified, all = sampled_trees)
}

model_statistics <- function(models, replicate_id, sample_n) {
  model_names <- names(models)
  rows <- lapply(model_names, function(model_name) {
    fit <- models[[model_name]]
    if (is.null(fit)) {
      return(data.frame(replicate = replicate_id, seed = replicate_id,
                        n = sample_n, model = model_name,
                        converged = FALSE, AIC = NA_real_,
                        RMSE_in_sample = NA_real_, MAE_in_sample = NA_real_,
                        weibull_a = NA_real_))
    }
    errors <- residuals(fit)
    a_est <- if (model_name == "Weibull") unname(coef(fit)["a"]) else NA_real_
    data.frame(replicate = replicate_id, seed = replicate_id,
               n = sample_n, model = model_name, converged = TRUE,
               AIC = as.numeric(AIC(fit)),
               RMSE_in_sample = sqrt(mean(errors^2)),
               MAE_in_sample = mean(abs(errors)), weibull_a = a_est)
  })
  tab <- do.call(rbind, rows)
  valid <- is.finite(tab$AIC)
  if (any(valid)) {
    tab$delta_AIC <- NA_real_
    tab$delta_AIC[valid] <- tab$AIC[valid] - min(tab$AIC[valid])
    tab$selected <- FALSE
    tab$selected[which.min(replace(tab$AIC, !valid, Inf))] <- TRUE
  } else {
    tab$delta_AIC <- NA_real_
    tab$selected <- FALSE
  }
  tab
}

plot_reference_models <- function(site, reference_sample, models, reference_AIC,
                                  out_prefix) {
  available <- models[!vapply(models, is.null, logical(1))]
  x_grid <- data.frame(new_DBH = seq(min(reference_sample$new_DBH),
                                      max(reference_sample$new_DBH), length.out = 300))
  pdf(paste0(out_prefix, "_five_models.pdf"), width = 8, height = 6)
  plot(H_Vertex_mean ~ new_DBH, data = reference_sample,
       xlab = "DBH (cm)", ylab = "Vertex mean height (m)",
       main = paste("D-H models -", site), pch = 16,
       col = ifelse(reference_sample$sample_type == "tall_extra", "tomato3", "black"))
  for (j in seq_along(available)) {
    predictions <- tryCatch(predict(available[[j]], newdata = x_grid),
                            error = function(e) rep(NA_real_, nrow(x_grid)))
    lines(x_grid$new_DBH, predictions, col = j + 1, lwd = 2)
  }
  legend("bottomright", legend = names(available), col = seq_along(available) + 1,
         lty = 1, lwd = 2, bty = "n", cex = 0.75)
  legend("topleft", legend = c("stratified", "tall_extra"),
         pch = 16, col = c("black", "tomato3"), bty = "n", cex = 0.8)
  dev.off()

  valid <- reference_AIC[reference_AIC$converged, , drop = FALSE]
  if (nrow(valid)) {
    winner <- valid$model[which.min(valid$AIC)]
    pdf(paste0(out_prefix, "_residuals.pdf"), width = 8, height = 6)
    plot(reference_sample$new_DBH, residuals(models[[winner]]),
         xlab = "DBH (cm)", ylab = "Observed - fitted height (m)", pch = 16,
         col = ifelse(reference_sample$sample_type == "tall_extra", "tomato3", "black"),
         main = paste("Residuals -", winner, "-", site))
    abline(h = 0, lty = 2)
    dev.off()
  }
  parameter_rows <- lapply(names(available), function(nm) {
    cf <- coef(available[[nm]])
    data.frame(model = nm, parameter = names(cf), estimate = unname(cf))
  })
  if (length(parameter_rows)) {
    write.csv(do.call(rbind, parameter_rows),
              paste0(out_prefix, "_parameters.csv"), row.names = FALSE)
  }
}

run_site <- function(site) {
  cat("\n-----", site, "-----\n")
  input_file <- file.path(data_dir, paste0(site, "_clean.xlsx"))
  if (!file.exists(input_file)) stop("Missing input file: ", input_file)
  raw_data <- readxl::read_excel(input_file)
  required <- c("num_tag", "scientificName", "sample_type", "stratum",
                "new_DBH", "H_Vertex_mean", "height_quality")
  missing <- setdiff(required, names(raw_data))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))

  excluded_palms <- raw_data[is_palm_record(raw_data), , drop = FALSE]
  write.csv(excluded_palms, file.path(out_dir, paste0("DH_", site, "_excluded_palms.csv")),
            row.names = FALSE, na = "")
  raw_data <- raw_data[!is_palm_record(raw_data), , drop = FALSE]

  eligible_trees <- raw_data %>%
    mutate(new_DBH = as.numeric(new_DBH),
           H_Vertex_mean = as.numeric(H_Vertex_mean)) %>%
    filter(is.finite(new_DBH), new_DBH > 0,
           is.finite(H_Vertex_mean), H_Vertex_mean > 0,
           sample_type %in% c("stratified", "tall_extra"))
  if (only_good_quality) {
    eligible_trees <- eligible_trees %>% filter(height_quality == "good")
  }

  if (site == "assis") {
    dbh_breaks <- c(-Inf, 8, 12, 20, Inf)
  } else {
    dbh_breaks <- c(-Inf, 10, 20, 30, Inf)
  }
  eligible_trees$DBH_size_class <- cut(
    eligible_trees$new_DBH, breaks = dbh_breaks, right = FALSE,
    include.lowest = TRUE, labels = c("S1", "S2", "S3", "S4")
  )
  stratified_pool <- eligible_trees %>% filter(sample_type == "stratified")
  tall_extra_trees <- eligible_trees %>% filter(sample_type == "tall_extra")
  if (!nrow(stratified_pool)) stop("No stratified trees available for: ", site)

  out_prefix <- file.path(out_dir, paste0(
    "DH_", site, "_stratified_plus_all_tall_extra",
    if (only_good_quality) "_good_quality" else ""
  ))
  repeated_results <- vector("list", n_replicates)

  for (replicate_id in seq_len(n_replicates)) {
    # seed 1 is reproducible; exact sampled IDs may differ from the old
    # dplyr::slice_sample implementation because the sampler differs.
    set.seed(replicate_id)
    draw <- draw_replicate(stratified_pool, tall_extra_trees)
    models <- fit_five_models(draw$all)
    stats <- model_statistics(models, replicate_id, nrow(draw$all))
    repeated_results[[replicate_id]] <- stats

    if (replicate_id == 1L) {
      write.csv(draw$all, paste0(out_prefix, "_subsample.csv"), row.names = FALSE)
      class_counts <- as.data.frame(table(draw$all$sample_type,
                                          draw$all$DBH_size_class))
      names(class_counts) <- c("sample_type", "DBH_size_class", "n_trees")
      write.csv(class_counts, paste0(out_prefix, "_class_counts.csv"),
                row.names = FALSE)
      write.csv(stats[stats$converged, c("model", "AIC", "delta_AIC", "n")],
                paste0(out_prefix, "_AIC.csv"), row.names = FALSE)
      plot_reference_models(site, draw$all, models, stats, out_prefix)
      if (!is.null(models$Weibull)) {
        wb_a <- unname(coef(models$Weibull)["a"])
        if (wb_a > 3 * max(draw$all$H_Vertex_mean)) {
          message(site, ": WARNING - Weibull asymptote a = ",
                  round(wb_a, 2), " m exceeds 3x observed maximum height. ",
                  "Check parameter identifiability and avoid extrapolation.")
        }
      }
    }
    if (replicate_id %% 25L == 0L) {
      cat("  Completed", replicate_id, "of", n_replicates, "subsamples\n")
    }
  }

  all_results <- do.call(rbind, repeated_results)
  all_results$weibull_high_asymptote <- with(
    all_results, ifelse(model == "Weibull" & is.finite(weibull_a),
                        weibull_a > 3 * max(eligible_trees$H_Vertex_mean), NA)
  )
  write.csv(all_results, paste0(out_prefix, "_AIC_repeated_",
                                   n_replicates, ".csv"),
            row.names = FALSE)

  model_names <- unique(all_results$model)
  summary_rows <- lapply(model_names, function(nm) {
    dd <- all_results[all_results$model == nm, , drop = FALSE]
    valid_delta <- dd$delta_AIC[is.finite(dd$delta_AIC)]
    median_delta <- if (length(valid_delta)) median(valid_delta) else NA_real_
    mean_delta <- if (length(valid_delta)) mean(valid_delta) else NA_real_
    a_flags <- dd$weibull_high_asymptote
    pct_high_a <- if (nm == "Weibull" && any(!is.na(a_flags))) {
      100 * mean(a_flags, na.rm = TRUE)
    } else NA_real_
    data.frame(model = nm,
               fit_success = sum(dd$converged),
               fit_success_pct = 100 * mean(dd$converged),
               n_selected = sum(dd$selected),
               selected_pct = 100 * mean(dd$selected),
               median_delta_AIC = median_delta,
               mean_delta_AIC = mean_delta,
               high_weibull_a_pct = pct_high_a)
  })
  selection_summary <- do.call(rbind, summary_rows)
  selection_summary <- selection_summary[order(-selection_summary$selected_pct), ]
  write.csv(selection_summary,
            paste0(out_prefix, "_model_selection_stability.csv"),
            row.names = FALSE)

  pdf(paste0(out_prefix, "_selection_frequency.pdf"), width = 8, height = 5)
  barplot(selection_summary$selected_pct,
          names.arg = selection_summary$model, las = 2,
          ylab = "Selected as minimum AIC (%)",
          main = paste("Model selection across", n_replicates, "subsamples -", site),
          ylim = c(0, 100))
  dev.off()

  cat("\nSelection and fit success (%):\n")
  print(selection_summary, row.names = FALSE)
  all_converged <- sum(vapply(repeated_results, function(z) all(z$converged),
                               logical(1)))
  cat("All five models converged in", all_converged,
      "of", n_replicates, "replicates.\n")
  invisible(selection_summary)
}

results_by_site <- setNames(lapply(sites_to_run, run_site), sites_to_run)
cat("\nDone. Outputs saved in:", out_dir, "\n")

# INTERPRETATION NOTES
# - The 200 draws are NOT 200 independent datasets (and not cross-validation).
# - Tall_extra are fixed in all draws; only stratified membership changes.
# - Compare AIC/Delta AIC only within each draw, not across sites.
# - RMSE_in_sample and MAE_in_sample are fitting errors, NOT predictive CV errors.
# - If Weibull a becomes implausibly large, the asymptote may be poorly identified;
#   mathematical convergence alone is not sufficient to claim a sensible model.
# - DBH class limits are provisional and can be updated after discussion with Renato.
