# 02_height_comparison.R
# Visual vs Vertex tree-height method comparison

# All valid paired trees are included (stratified + tall_extra).

# 1. PACKAGES 
# install.packages(c("car", "performance", "see"))
# install.packages("qqplotr")
# Run this command once if any package is missing:
# install.packages(c("readxl", "dplyr", "ggplot2", "smatr"))
library(readxl)
library(dplyr)
library(ggplot2)
library(smatr)
library(car)
library(performance)
# 2. INPUT AND OUTPUT PATHS 
data_dir <- "./data/derived-data"
out_dir <- here::here("outputs", "method comparison")

files <- c(
  assis = "assis_reclassified.xlsx",
  caetetus = "caetetus_clean.xlsx",
  carlosbothelos = "carlosbothelos_clean.xlsx"
)

# Height class labels for each site
stratum_labels <- list(
  assis = c(
    S1 = "1.5-7.5",
    S2 = "7.5-10",
    S3 = "10-12.5",
    S4 = ">12.5"
  ),
  caetetus = c(
    S1 = "1.5-7.5",
    S2 = "7.5-12.5",
    S3 = "12.5-17.5",
    S4 = ">17.5"
  ),
  carlosbothelos = c(
    S1 = "1.5-7.5",
    S2 = "7.5-12.5",
    S3 = "12.5-17.5",
    S4 = ">17.5"
  )
)
site_titles <- c(
  assis = "Savanna forest",
  caetetus = "Semideciduous forest",
  carlosbothelos = "Atlantic rainforest"
)

#create output folder if it doesn't exist
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 3. FUNCTION FOR GROUPED ERROR METRICS 
# The difference is always Visual minus Vertex.
group_metrics <- function(site_data, group_name) {
  site_data %>%
    group_by(across(all_of(group_name))) %>%
    summarise(
      n = n(),
      bias = mean(DeltaH),
      MAE = mean(abs(DeltaH)),
      RMSE = sqrt(mean(DeltaH^2)),
      .groups = "drop"
    )
}

# 4. ANALYZE EACH SITE
for (site in names(files)) {
  
  file_name <- files[[site]]

  # Read the corrected field dataset without renaming columns.
  file_path <- file.path(data_dir, file_name)
  if (!file.exists(file_path)) stop("Input file not found: ", file_path)
  site_data <- read_excel(file_path)

  required_columns <- c(
    "Hmax", "H_Vertex_m", "H_Vertex_m2", "H_Vertex_mean",
    "stratum", "new_DBH", "stem_form", "height_quality"
  )
  missing_columns <- setdiff(required_columns, names(site_data))
  if (length(missing_columns) > 0) {
    stop(site, ": missing columns: ", paste(missing_columns, collapse = ", "))
  }

  # Use all trees with valid Visual and Vertex heights.
  # Do not separate the sample by sample_type.
  site_data <- site_data %>%
    filter(
      !is.na(Hmax), !is.na(H_Vertex_mean),
      Hmax > 0, H_Vertex_mean > 0
    )

  # Check that H_Vertex_mean equals the average of the two Vertex readings.
  # Allow a difference of up to 0.01 m to account for rounding.
  vertex_mean_check <- site_data %>%
    mutate(
      Vertex_mean_calculated = (H_Vertex_m + H_Vertex_m2) / 2,
      Vertex_mean_difference = H_Vertex_mean - Vertex_mean_calculated
    )
  vertex_mean_mismatches <- vertex_mean_check %>%
    filter(
      is.na(H_Vertex_m) | is.na(H_Vertex_m2) |
      !is.finite(Vertex_mean_calculated) |
      abs(Vertex_mean_difference) > 0.01
    )
  if (nrow(vertex_mean_mismatches) > 0) {
    write.csv(
      vertex_mean_mismatches,
      file.path(out_dir, paste0(site, "_vertex_mean_mismatches.csv")),
      row.names = FALSE
    )
    stop(site, ": Vertex mean does not match the two readings for ",
         nrow(vertex_mean_mismatches), " tree(s). See the mismatch CSV file.")
  }
  message(site, ": Vertex mean check passed for ",
          nrow(site_data), " paired trees.")

  site_data <- site_data %>%
    mutate(
      DeltaH = Hmax - H_Vertex_mean,
      DeltaH_log = log(Hmax) - log(H_Vertex_mean)
    )

  if (nrow(site_data) < 3) {
    stop(site, ": at least three paired heights are needed")
  }

  # 4.1 BIAS, MAE AND RMSE -----------------------------------
  bias <- mean(site_data$DeltaH)
  MAE  <- mean(abs(site_data$DeltaH))
  RMSE <- sqrt(mean(site_data$DeltaH^2))

  
  # 4.2 NORMALITY AND PAIRED TEST ON LOG SCALE
  
  # Check normality before and after log transformation
  normality_test_raw <- shapiro.test(site_data$DeltaH)
  normality_test <- shapiro.test(site_data$DeltaH_log)
  
  # Paired test on log-transformed heights
  if (normality_test$p.value >= 0.05) {
    
    paired_test <- t.test(
      site_data$DeltaH_log,
      mu = 0
    )
    
    paired_test_name <- "Paired t-test on log scale"
    
  } else {
    
    paired_test <- wilcox.test(
      site_data$DeltaH_log,
      mu = 0,
      exact = FALSE
    )
    
    paired_test_name <- "Wilcoxon signed-rank test on log scale"
  }
  

  # 4.3 STANDARDISED MAJOR AXIS REGRESSION --------------------
  # Both Visual and Vertex heights contain measurement error.
  sma_model <- smatr::sma(
    Hmax ~ H_Vertex_mean,
    data = site_data,
    method = "SMA"
  )

  # For a single unweighted SMA line, its slope is
  # sign(r) * SD(y) / SD(x). These values are used for plotting.
  correlation <- cor(site_data$H_Vertex_mean, site_data$Hmax)
  SMA_slope <- sign(correlation) *
    sd(site_data$Hmax) / sd(site_data$H_Vertex_mean)
  SMA_intercept <- mean(site_data$Hmax) -
    SMA_slope * mean(site_data$H_Vertex_mean)

  # 4.4 STRATIFIED DIAGNOSTICS -------------------------------
  # S1-S4 correspond to the predefined visual-height strata.
  by_stratum <- group_metrics(site_data, "stratum")

  # Only the categories recorded for this study are used.
  # Trees with missing categories remain in the main analysis.
  stem_data <- site_data %>%
    filter(stem_form %in% c("straight", "inclined"))
  quality_data <- site_data %>%
    filter(height_quality %in% c("good", "uncertain"))

  by_stem_form <- group_metrics(stem_data, "stem_form")
  by_height_quality <- group_metrics(quality_data, "height_quality")

  
  
  # 4.5 LINEAR MODEL WITH COVARIATES -------------------------
  
  df <- site_data %>%
    filter(
      stem_form %in% c("straight", "inclined"),
      height_quality %in% c("good", "uncertain")
    )
  
  # Log ratio between height measurement methods
  df$d <- log(df$Hmax) - log(df$H_Vertex_mean)
  
  # Encode covariates
  df$incl <- ifelse(df$stem_form == "inclined", 1, 0)
  df$block <- ifelse(df$height_quality == "uncertain", 1, 0)
  
  # Equivalent to the paired t-test
  t.test(df$d)
  summary(lm(d ~ 1, data = df))
  
  # Center covariates
  df$incl_c <- as.numeric(scale(df$incl, scale = FALSE))
  df$block_c <- as.numeric(scale(df$block, scale = FALSE))
  
  # Linear model with covariates
  m <- lm(d ~ incl_c + block_c, data = df)
  
  summary(m)
  confint(m)
  
  # Back-transformed coefficients
  exp(coef(m))
  exp(confint(m))
  
  
  # Model diagnostics
  png(
    file.path(out_dir, paste0(site, "_model_diagnostics.png")),
    width = 2400, height = 2400, res = 300
  )
  
  par(mfrow = c(2, 2))
  plot(m)
  dev.off()
  
  # Collinearity
  vif_results <- car::vif(m)
  
  # Overall model checks
  model_check <- performance::check_model(m)
  
  # Save overall model checks
  png(
    file.path(out_dir, paste0(site, "_model_check.png")),
    width = 3000, height = 2400, res = 300
  )
  
  print(plot(model_check))
  dev.off()
  
  
  
  # 5. SAVE NUMERIC RESULTS ----------------------------------
  summary_table <- data.frame(
    site = site,
    n = nrow(site_data),
    bias = bias,
    MAE = MAE,
    RMSE = RMSE,
    Shapiro_raw_p = normality_test_raw$p.value,
    Shapiro_log_p = normality_test$p.value,
    paired_test = paired_test_name,
    paired_test_p = paired_test$p.value,
    SMA_slope = SMA_slope,
    SMA_intercept = SMA_intercept
  )

  write.csv(summary_table,
            file.path(out_dir, paste0(site, "_summary.csv")),
            row.names = FALSE)
  write.csv(by_stratum,
            file.path(out_dir, paste0(site, "_by_stratum.csv")),
            row.names = FALSE)
  write.csv(by_stem_form,
            file.path(out_dir, paste0(site, "_by_stem_form.csv")),
            row.names = FALSE)
  write.csv(by_height_quality,
            file.path(out_dir, paste0(site, "_by_height_quality.csv")),
            row.names = FALSE)

  
  writeLines(
    c(
      paste("Site:", site),
      "",
      "Shapiro-Wilk test of raw paired differences:",
      capture.output(normality_test_raw),
      "",
      "Shapiro-Wilk test of log height ratios:",
      capture.output(normality_test),
      "",
      paste("Paired test:", paired_test_name),
      capture.output(paired_test),
      "",
      "Standardised Major Axis regression:",
      capture.output(summary(sma_model))
    ),
    file.path(out_dir, paste0(site, "_statistical_tests.txt"))
  )
  
  
  
  writeLines(
    c(
      paste("Site:", site),
      paste("Number of trees:", nobs(m)),
      "",
      "Linear model with centered covariates:",
      capture.output(summary(m)),
      "",
      "Confidence intervals (log scale):",
      capture.output(confint(m)),
      "",
      "Back-transformed coefficients:",
      capture.output(exp(coef(m))),
      "",
      "Back-transformed confidence intervals:",
      capture.output(exp(confint(m))),
      "",
      "Variance inflation factors:",
      capture.output(vif_results)
    ),
    file.path(out_dir, paste0(site, "_covariate_model.txt"))
  )
  
  
  # Create a summary table of model coefficients
  covariate_table <- data.frame(
    term = names(coef(m)),
    estimate_log = coef(m),
    std_error = coef(summary(m))[, "Std. Error"],
    t_value = coef(summary(m))[, "t value"],
    p_value = coef(summary(m))[, "Pr(>|t|)"],
    CI_lower_log = confint(m)[, 1],
    CI_upper_log = confint(m)[, 2],
    ratio = exp(coef(m)),
    CI_lower_ratio = exp(confint(m)[, 1]),
    CI_upper_ratio = exp(confint(m)[, 2]),
    percent_change = 100 * (exp(coef(m)) - 1),
    percent_CI_lower = 100 * (exp(confint(m)[, 1]) - 1),
    percent_CI_upper = 100 * (exp(confint(m)[, 2]) - 1)
  )
  
  # Save coefficient table
  write.csv(
    covariate_table,
    file.path(out_dir, paste0(site, "_covariate_coefficients.csv")),
    row.names = FALSE
  )
  

  # 6. GRAPHS ------------------------------------------------
  plot_theme <- theme_bw(base_size = 12)
  save_plot <- function(plot_object, plot_name) {
    ggsave(
      file.path(out_dir, paste0(site, "_", plot_name, ".png")),
      plot = plot_object, width = 7, height = 5, dpi = 300
    )
  }

  # 6.1 Visual vs Vertex: 1:1 line and fitted SMA line.
  axis_limit <- 1.05 * max(site_data$Hmax, site_data$H_Vertex_mean)
  visual_vertex_plot <- ggplot(site_data, aes(x = H_Vertex_mean, y = Hmax)) +
    geom_point(alpha = 0.6) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
    geom_abline(intercept = SMA_intercept, slope = SMA_slope) +
    coord_equal(xlim = c(0, axis_limit), ylim = c(0, axis_limit)) +
    labs(
      title = paste(site, "- Visual vs Vertex (SMA)"),
      x = "H_Vertex_mean (m)", y = "Hmax (Visual, m)"
    ) + plot_theme
  save_plot(visual_vertex_plot, "visual_vs_vertex_SMA")

  # 6.2 Bias against Vertex height with LOESS smoother.
  bias_height_plot <- ggplot(site_data, aes(x = H_Vertex_mean, y = DeltaH)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(alpha = 0.6) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE) +
    labs(
      title = paste(site, "- Visual minus Vertex by tree height"),
      x = "H_Vertex_mean (m)", y = "DeltaH (m)"
    ) + plot_theme
  save_plot(bias_height_plot, "DeltaH_vs_height_LOESS")

  # 6.3 Normality diagnostic for paired differences.
  qq_plot <- ggplot(site_data, aes(sample = DeltaH)) +
    stat_qq() + stat_qq_line() +
    labs(title = paste(site, "- Q-Q plot of paired differences")) +
    plot_theme
  save_plot(qq_plot, "DeltaH_QQ_plot")
  
  qq_log_plot <- ggplot(
    site_data, aes(sample = DeltaH_log)
  ) +
    stat_qq() +
    stat_qq_line() +
    labs(
      title = paste(site, "- Q-Q plot of log height ratios")
    ) +
    plot_theme
  
  save_plot(qq_log_plot, "DeltaH_log_QQ_plot")
  
  # 6.4 Diagnostics by height stratum.
  stratum_plot <- ggplot(site_data, aes(x = stratum, y = DeltaH)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(notch = TRUE) +
    scale_x_discrete(labels = stratum_labels[[site]]) +
    labs(
      title = paste(site_titles[[site]], "- Visual minus Vertex by height stratum"),
      x = "Height class (m)",
      y = "DeltaH (m)"
    ) + plot_theme
  
  save_plot(stratum_plot, "DeltaH_by_stratum")
  
  # 6.4b Log differences by height stratum
  stratum_log_plot <- ggplot(
    site_data, aes(x = stratum, y = DeltaH_log)
  ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(notch = TRUE) +
    scale_x_discrete(labels = stratum_labels[[site]]) +
    labs(
      title = paste(site_titles[[site]], "- Log height ratio by stratum"),
      x = "Height class (m)",
      y = "log(Visual / Vertex)"
    ) + plot_theme
  
  save_plot(stratum_log_plot, "DeltaH_log_by_stratum")
  

  # 6.5 Diagnostics by DBH.
  dbh_plot <- ggplot(site_data, aes(x = new_DBH, y = DeltaH)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(alpha = 0.6) +
    labs(
      title = paste(site, "- Visual minus Vertex by DBH"),
      x = "new_DBH (cm)", y = "DeltaH (m)"
    ) + plot_theme
  save_plot(dbh_plot, "DeltaH_vs_DBH")

  # 6.6 Diagnostics by straight/inclined stem form.
  stem_plot <- ggplot(stem_data, aes(x = stem_form, y = DeltaH)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(notch = TRUE) +
    labs(
      title = paste(site, "- Visual minus Vertex by stem form"),
      x = "stem_form", y = "DeltaH (m)"
    ) + plot_theme
  save_plot(stem_plot, "DeltaH_by_stem_form")

  # 6.7 Diagnostics by good/uncertain height quality.
  quality_plot <- ggplot(quality_data, aes(x = height_quality, y = DeltaH)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(notch = TRUE) +
    labs(
      title = paste(site, "- Visual minus Vertex by height quality"),
      x = "height_quality", y = "DeltaH (m)"
    ) + plot_theme
  save_plot(quality_plot, "DeltaH_by_height_quality")

  # 6.8 SENSITIVITY ANALYSIS - STRAIGHT TREES ONLY
  
  # Straight trees only
  straight_data <- site_data %>%
    filter(stem_form == "straight")
  
  # DeltaH by stratum
  straight_delta_plot <- ggplot(
    straight_data, aes(x = stratum, y = DeltaH)
  ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(notch = TRUE) +
    scale_x_discrete(labels = stratum_labels[[site]]) +
    labs(
      title = paste(site_titles[[site]], "- Straight trees only"),
      x = "Height class (m)",
      y = "DeltaH (m)"
    ) + plot_theme
  
  save_plot(straight_delta_plot, "straight_DeltaH_by_stratum")
  
  # Log DeltaH by stratum
  straight_log_plot <- ggplot(
    straight_data, aes(x = stratum, y = DeltaH_log)
  ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(notch = TRUE) +
    scale_x_discrete(labels = stratum_labels[[site]]) +
    labs(
      title = paste(site_titles[[site]], "- Straight trees only"),
      x = "Height class (m)",
      y = "log(Visual / Vertex)"
    ) + plot_theme
  
  save_plot(straight_log_plot, "straight_DeltaH_log_by_stratum")
  
  message(
    site, ": n = ", nrow(site_data),
    ", bias = ", round(bias, 2),
    ", MAE = ", round(MAE, 2),
    ", RMSE = ", round(RMSE, 2)
  )
  
  # Keep results in the Global Environment
  assign(paste0(site, "_data"), site_data)
  assign(paste0(site, "_summary"), summary_table)
  assign(paste0(site, "_bias"), bias)
  assign(paste0(site, "_MAE"), MAE)
  assign(paste0(site, "_RMSE"), RMSE)
  
  # Statistical tests and models
  assign(paste0(site, "_normality_test"), normality_test)
  assign(paste0(site, "_paired_test"), paired_test)
  assign(paste0(site, "_sma_model"), sma_model)
  
  # Grouped results
  assign(paste0(site, "_by_stratum"), by_stratum)
  assign(paste0(site, "_by_stem_form"), by_stem_form)
  assign(paste0(site, "_by_height_quality"), by_height_quality)
  
  # Graphs
  assign(paste0(site, "_visual_vertex_plot"), visual_vertex_plot)
  assign(paste0(site, "_bias_height_plot"), bias_height_plot)
  assign(paste0(site, "_qq_plot"), qq_plot)
  assign(paste0(site, "_stratum_plot"), stratum_plot)
  assign(paste0(site, "_dbh_plot"), dbh_plot)
  assign(paste0(site, "_stem_plot"), stem_plot)
  assign(paste0(site, "_quality_plot"), quality_plot)
  
  assign(paste0(site, "_covariate_data"), df)
  assign(paste0(site, "_covariate_model"), m)
  assign(paste0(site, "_covariate_CI"), confint(m))
  assign(paste0(site, "_covariate_VIF"), car::vif(m))
  
  assign(paste0(site, "_stratum_log_plot"), stratum_log_plot)

  assign(paste0(site, "_normality_test_raw"),
         normality_test_raw)
  
  assign(paste0(site, "_covariate_table"),
         covariate_table)
  
  assign(paste0(site, "_covariate_CI_exp"),
         exp(confint(m)))
  
  assign(paste0(site, "_model_check"),
         model_check)
}

