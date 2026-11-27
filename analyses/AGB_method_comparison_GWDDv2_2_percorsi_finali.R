# ============================================================================
# ANALYSIS 1 - METHOD COMPARISON: AGB visual vs AGB Vertex
# Wood density: Global Wood Density Database v2.2 (GWDD, Fischer et al. 2026)
# ============================================================================
# Stand-alone script OR add-on after your height method comparison.
# Uses explicit Windows project path; no need to change the working directory.
# Files needed inside data/raw-data:
#   gwddagg_v2.2_binomial.csv
#   gwddagg_v2.2_genus.csv
# Cleaned tree datasets inside data/derived-data:
#   assis_clean.xlsx
#   caetetus_clean.xlsx
# Outputs: analysis/AGB_method_comparison/
# No built-in BIOMASS database, no invented default wood-density values.
# ============================================================================

library(readxl)
library(dplyr)
library(ggplot2)

# 1. PROJECT SETTINGS -------------------------------------------------------
site <- "assis"           # change to "caetetus" for the second site
site <- tolower(site)
if (!site %in% c("assis", "caetetus")) {
  stop("site must be 'assis' or 'caetetus'")
}

project_dir <- "C:/Users/Lucre/OneDrive/Desktop/FIELDWORKS/heights_comp"
raw_dir <- file.path(project_dir, "data", "raw-data")
derived_dir <- file.path(project_dir, "data", "derived-data")
out_dir <- file.path(project_dir, "analysis", "AGB_method_comparison")
if (!dir.exists(raw_dir)) {
  stop("Folder not found: ", raw_dir,
       "\nCheck the Windows folder path above.")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

binomial_file <- file.path(raw_dir, "gwddagg_v2.2_binomial.csv")
genus_file <- file.path(raw_dir, "gwddagg_v2.2_genus.csv")
for (f in c(binomial_file, genus_file)) {
  if (!file.exists(f)) stop("GWDD file missing: ", f)
}

excel_name <- paste0(site, "_clean.xlsx")
input_file <- file.path(derived_dir, excel_name)
if (!file.exists(input_file)) {
  stop("Cleaned Excel file missing: ", input_file,
       "\nCheck the data/derived-data folder.")
}

# 2. LOAD PAIRED TREE HEIGHTS ----------------------------------------------
raw_agb <- readxl::read_excel(input_file)
required <- c("num_tag", "scientificName", "sample_type", "new_DBH",
              "Hmax", "H_Vertex_mean", "height_quality")
missing_cols <- setdiff(required, names(raw_agb))
if (length(missing_cols)) {
  stop("Missing columns in Excel: ", paste(missing_cols, collapse = ", "))
}

agb_data <- raw_agb %>%
  transmute(
    num_tag = as.character(num_tag),
    scientificName = trimws(as.character(scientificName)),
    sample_type = trimws(as.character(sample_type)),
    height_quality = as.character(height_quality),
    DBH_cm = as.numeric(new_DBH),
    H_visual_m = as.numeric(Hmax),
    H_vertex_m = as.numeric(H_Vertex_mean)
  ) %>%
  filter(sample_type %in% c("stratified", "tall_extra"),
         is.finite(DBH_cm), DBH_cm > 0,
         is.finite(H_visual_m), H_visual_m > 0,
         is.finite(H_vertex_m), H_vertex_m > 0)

if (nrow(agb_data) == 0) stop("No trees with valid paired height measurements.")

# The Chave 2014 woody-tree equation is not automatically appropriate for palms.
# Update this list after checking the taxonomic inventory of any further sites.
palm_genera <- c("Syagrus", "Euterpe", "Attalea", "Bactris", "Geonoma")
first_word <- sub("[[:space:]].*$", "", agb_data$scientificName)
is_palm <- first_word %in% palm_genera
cat("Palm records excluded from AGB analysis:", sum(is_palm), "\n")
if (any(is_palm)) {
  write.csv(agb_data[is_palm, ],
            file.path(out_dir, paste0(site, "_excluded_palms.csv")),
            row.names = FALSE)
}
agb_data <- agb_data[!is_palm, , drop = FALSE]

# 3. READ THE TWO GWDD v2.2 AGGREGATED TABLES -----------------------------
# The official documentation names 'wsg_est' as the modeled estimated value.
# We use the binomial file first; unmatched trees use the genus file.
# No global-average or stand-average fallback is applied.
wd_binomial <- read.csv(binomial_file, stringsAsFactors = FALSE,
                        check.names = FALSE, fileEncoding = "UTF-8-BOM")
wd_genus <- read.csv(genus_file, stringsAsFactors = FALSE,
                     check.names = FALSE, fileEncoding = "UTF-8-BOM")

# Flexible detection of taxon column names: validates actual scientific names.
# This avoids assuming a particular label for the taxon in the Zenodo CSV.
find_column <- function(dat, candidates) {
  nm <- names(dat)
  hit <- match(tolower(candidates), tolower(nm))
  hit <- hit[!is.na(hit)]
  if (length(hit)) nm[hit[1]] else NULL
}

parse_genus <- function(x) {
  x <- trimws(as.character(x))
  y <- sub("[[:space:]].*$", "", x)
  valid <- !is.na(y) & grepl("^[A-Z][a-zA-Z-]+$", y) &
    !(tolower(y) %in% c("indet", "unknown", "sp", "unidentified"))
  y[!valid] <- NA_character_
  tolower(y)
}

parse_binomial <- function(x) {
  x <- trimws(as.character(x))
  vapply(x, function(s) {
    if (is.na(s) || !nzchar(s)) return(NA_character_)
    tok <- strsplit(s, "[[:space:]]+")[[1]]
    if (length(tok) < 2 ||
        !grepl("^[A-Z][a-zA-Z-]+$", tok[1]) ||
        !grepl("^[a-z][a-z-]+$", tok[2]) ||
        tolower(tok[2]) %in% c("sp", "spp", "cf", "aff", "indet")) {
      return(NA_character_)
    }
    tolower(paste(tok[1], tok[2]))
  }, character(1), USE.NAMES = FALSE)
}

find_density <- function(dat, file_label) {
  col <- find_column(dat, "wsg_est")
  if (is.null(col)) {
    stop(file_label, ": wsg_est not found. Available columns: ",
         paste(names(dat), collapse = ", "))
  }
  value <- suppressWarnings(as.numeric(dat[[col]]))
  if (!any(is.finite(value) & value > 0)) {
    stop(file_label, ": no valid positive wsg_est values found.")
  }
  value
}

find_binomial_keys <- function(dat) {
  priority <- c("binomial", "binomial_name", "taxon_binomial", "scientificName",
                "scientific_name", "species_name", "accepted_name", "taxon",
                "taxon_name", "species", "name")
  other <- grep("binom|scientific|species|taxon|name", names(dat),
                ignore.case = TRUE, value = TRUE)
  columns <- unique(c(priority, other))
  for (candidate in columns) {
    col <- find_column(dat, candidate)
    if (is.null(col)) next
    key <- parse_binomial(dat[[col]])
    if (sum(!is.na(key)) > 0) {
      cat("GWDD binomial taxon column identified:", col, "\n")
      return(key)
    }
  }
  # Also support tables with genus and species epithet in separate columns.
  g_col <- find_column(dat, "genus")
  s_col <- find_column(dat, c("specificEpithet", "species", "epithet"))
  if (!is.null(g_col) && !is.null(s_col)) {
    key <- parse_binomial(paste(dat[[g_col]], dat[[s_col]]))
    if (any(!is.na(key))) return(key)
  }
  stop("Cannot identify taxon names in GWDD binomial file. Columns: ",
       paste(names(dat), collapse = ", "))
}

find_genus_keys <- function(dat) {
  priority <- c("genus", "genus_name", "taxon", "taxon_name", "name")
  for (candidate in priority) {
    col <- find_column(dat, candidate)
    if (is.null(col)) next
    x <- trimws(as.character(dat[[col]]))
    # Genus-level tables should contain single-word taxon names.
    valid <- !is.na(x) & grepl("^[A-Z][a-zA-Z-]+$", x)
    if (any(valid)) {
      cat("GWDD genus taxon column identified:", col, "\n")
      keys <- tolower(x)
      keys[!valid] <- NA_character_
      return(keys)
    }
  }
  stop("Cannot identify genus names in GWDD genus file. Columns: ",
       paste(names(dat), collapse = ", "))
}

wd_species_lookup <- data.frame(
  taxon_key = find_binomial_keys(wd_binomial),
  rho = find_density(wd_binomial, "GWDD binomial"),
  stringsAsFactors = FALSE
)
wd_genus_lookup <- data.frame(
  taxon_key = find_genus_keys(wd_genus),
  rho = find_density(wd_genus, "GWDD genus"),
  stringsAsFactors = FALSE
)

# Each species/genus should appear once in the corresponding aggregated CSV.
validate_lookup <- function(dat, label) {
  dat <- dat[!is.na(dat$taxon_key) & is.finite(dat$rho) & dat$rho > 0, ]
  if (anyDuplicated(dat$taxon_key)) {
    dups <- unique(dat$taxon_key[duplicated(dat$taxon_key)])
    stop(label, ": duplicated taxon keys; check CSV before continuing: ",
         paste(head(dups, 5), collapse = ", "))
  }
  dat
}
wd_species_lookup <- validate_lookup(wd_species_lookup, "GWDD binomial")
wd_genus_lookup <- validate_lookup(wd_genus_lookup, "GWDD genus")

# 4. MATCH EACH TREE FIRST BY SPECIES, THEN BY GENUS -----------------------
agb_data$species_key <- parse_binomial(agb_data$scientificName)
agb_data$genus_key <- parse_genus(agb_data$scientificName)

idx_species <- match(agb_data$species_key, wd_species_lookup$taxon_key)
idx_genus <- match(agb_data$genus_key, wd_genus_lookup$taxon_key)
rho_species <- wd_species_lookup$rho[idx_species]
rho_genus <- wd_genus_lookup$rho[idx_genus]

agb_data <- agb_data %>%
  mutate(
    rho_g_cm3 = dplyr::coalesce(rho_species, rho_genus),
    rho_level = case_when(
      !is.na(rho_species) ~ "species",
      is.na(rho_species) & !is.na(rho_genus) ~ "genus",
      TRUE ~ "unmatched"
    ),
    rho_database = ifelse(rho_level == "unmatched", NA_character_, "GWDD_v2.2_wsg_est")
  )

cat("\nWood-density match levels for", toupper(site), ":\n")
print(table(agb_data$rho_level, agb_data$sample_type))

# 5. COMPARE AGB FROM THE TWO HEIGHT MEASUREMENT METHODS ------------------
# Chave et al. (2014): AGB (kg/tree) = 0.0673 * (rho * D^2 * H)^0.976
# D in cm, H in m, wood specific gravity / density ~ g cm^-3.
# Divide by 1000 to obtain Mg/tree.
# Holding DBH and rho fixed ensures the difference is only due to H.
agb_data <- agb_data %>%
  mutate(
    delta_H_m = H_visual_m - H_vertex_m,
    delta_AGB_pct = 100 * ((H_visual_m / H_vertex_m)^0.976 - 1),
    AGB_visual_Mg = 0.0673 * (rho_g_cm3 * DBH_cm^2 * H_visual_m)^0.976 / 1000,
    AGB_vertex_Mg = 0.0673 * (rho_g_cm3 * DBH_cm^2 * H_vertex_m)^0.976 / 1000,
    delta_AGB_Mg = AGB_visual_Mg - AGB_vertex_Mg
  )

# Independent numeric check: height-ratio and AGB-ratio calculations coincide.
check_idx <- is.finite(agb_data$AGB_visual_Mg) &
  is.finite(agb_data$AGB_vertex_Mg) & agb_data$AGB_vertex_Mg > 0
if (any(check_idx)) {
  stopifnot(isTRUE(all.equal(
    agb_data$delta_AGB_pct[check_idx],
    100 * (agb_data$AGB_visual_Mg[check_idx] /
             agb_data$AGB_vertex_Mg[check_idx] - 1),
    tolerance = 1e-9, check.attributes = FALSE
  )))
}

# 6. SUMMARIES BY ORIGINAL SAMPLE TYPE ------------------------------------
# Summed AGB is for these sampled individuals WITH wood density only.
# No plot-wide extrapolation and NO Mg/ha output.
safe_sum <- function(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)

agb_summary <- agb_data %>%
  group_by(sample_type) %>%
  summarise(
    n_paired_heights = n(),
    n_with_wood_density = sum(is.finite(rho_g_cm3)),
    n_species_matches = sum(rho_level == "species"),
    n_genus_matches = sum(rho_level == "genus"),
    n_unmatched = sum(rho_level == "unmatched"),
    mean_delta_AGB_pct = mean(delta_AGB_pct),
    median_delta_AGB_pct = median(delta_AGB_pct),
    total_AGB_visual_Mg = safe_sum(AGB_visual_Mg),
    total_AGB_vertex_Mg = safe_sum(AGB_vertex_Mg),
    .groups = "drop"
  ) %>%
  mutate(
    total_delta_Mg = total_AGB_visual_Mg - total_AGB_vertex_Mg,
    total_delta_pct = ifelse(is.finite(total_AGB_vertex_Mg) &
                               total_AGB_vertex_Mg > 0,
                             100 * total_delta_Mg / total_AGB_vertex_Mg,
                             NA_real_)
  )

cat("\nAGB METHOD COMPARISON -", toupper(site), "\n")
print(agb_summary, width = Inf)

# 7. SAVE TABLES AND AUDIT FILES -----------------------------------------
prefix <- paste0("AGB_method_comparison_", site)
write.csv(agb_data,
          file.path(out_dir, paste0(prefix, "_per_tree.csv")), row.names = FALSE)
write.csv(agb_summary,
          file.path(out_dir, paste0(prefix, "_summary.csv")), row.names = FALSE)
write.csv(
  agb_data %>%
    distinct(scientificName, species_key, genus_key, rho_g_cm3,
             rho_level, rho_database),
  file.path(out_dir, paste0(prefix, "_wood_density_audit.csv")),
  row.names = FALSE
)
write.csv(
  agb_data %>% filter(rho_level == "unmatched") %>%
    select(num_tag, scientificName, sample_type, species_key, genus_key),
  file.path(out_dir, paste0(prefix, "_unmatched.csv")),
  row.names = FALSE
)

# 8. FIGURES ---------------------------------------------------------------
p_pct <- ggplot(agb_data, aes(x = DBH_cm, y = delta_AGB_pct)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(alpha = 0.7) +
  facet_wrap(~sample_type) +
  labs(x = "DBH (cm)", y = "AGB difference (% of Vertex-derived AGB)",
       title = paste("Visual vs Vertex: relative AGB difference -", site)) +
  theme_bw()
ggsave(file.path(out_dir, paste0(prefix, "_delta_pct_vs_DBH.png")),
       p_pct, width = 9, height = 5, dpi = 300)

if (any(check_idx)) {
  p_1to1 <- ggplot(agb_data[check_idx, ],
                   aes(x = AGB_vertex_Mg, y = AGB_visual_Mg)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey40") +
    geom_point(alpha = 0.7) +
    coord_equal() +
    facet_wrap(~sample_type) +
    labs(x = "AGB Vertex (Mg/tree)", y = "AGB Visual (Mg/tree)",
         title = paste("AGB estimates from two height methods -", site)) +
    theme_bw()
  ggsave(file.path(out_dir, paste0(prefix, "_AGB_1to1.png")),
         p_1to1, width = 9, height = 5, dpi = 300)
} else {
  warning("No matched wood density: absolute AGB cannot be calculated. ",
          "The exact relative percentage differences are still available.")
}

cat("\nResults saved in:", out_dir, "\n")

# References:
# Chave et al. (2014), Global Change Biology, DOI 10.1111/gcb.12629
# Fischer et al. (2026), New Phytologist, DOI 10.1111/nph.70860
# GWDD v2.2 archive: https://doi.org/10.5281/zenodo.20815517
