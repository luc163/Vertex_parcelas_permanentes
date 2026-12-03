# Prepare field data 
# Inputs:  data/raw-data/assisbig.xlsx, assis1.xlsx, caetetus.xlsx,
#          trees2sample_both_sample_type_eea_new.xlsx
# Outputs: data/derived-data/assis_clean.xlsx, caetetus_clean.xlsx

# Turns "16.09.2026" and Excel date numbers (e.g. "46302") into Date
to_date <- function(x) {
  x <- as.character(x)
  out <- as.Date(x, format = "%d.%m.%Y")
  serial <- is.na(out) & grepl("^[0-9]+(\\.[0-9]+)?$", x)
  out[serial] <- as.Date(as.numeric(x[serial]), origin = "1899-12-30")
  iso <- is.na(out) & grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}", x)
  out[iso] <- as.Date(substr(x[iso], 1, 10))
  out
}

# Caetetus: reference column structure
caetetus <- readxl::read_excel(here::here("data", "raw-data", "caetetus.xlsx"),
                               sheet = "Sheet1", col_types = "text")

# Assis: assisbig already has the Caetetus columns (two names differ)
assisbig <- readxl::read_excel(here::here("data", "raw-data", "assisbig.xlsx"),
                               sheet = "Sheet1", col_types = "text")
assisbig <- dplyr::rename(assisbig,
                          H_Vertex_mean = H_vertex_mean,  # same column, other spelling
                          observations  = ...17)          # column with no header

# Assis: assis1 lacks map_final, DBHmax and Hmax -> taken from the sampling list
# (one row per num_tag; tags listed twice differ only in sample_type)
trees2sample <- readxl::read_excel(here::here("data", "raw-data",
                                              "trees2sample_both_sample_type_eea_new.xlsx"),
                                   sheet = "Sheet1", col_types = "text") |>
  dplyr::distinct(num_tag, .keep_all = TRUE) |>
  dplyr::select(num_tag, subquad_new = subquad, map_final, DBHmax, Hmax)

assis1 <- readxl::read_excel(here::here("data", "raw-data", "assis1.xlsx"),
                             sheet = "data", col_types = "text") |>
  dplyr::left_join(trees2sample, by = "num_tag") |>
  # Q1-Q4 -> quad_* names used in Caetetus (Q1 = 0x0, Q4 = 10x0, Q3 = 10x10, Q2 = 0x10)
  dplyr::mutate(subquad = dplyr::coalesce(subquad_new,
                                          dplyr::recode(subquad,
                                                        Q1 = "quad_0x0",
                                                        Q4 = "quad_10x0",
                                                        Q3 = "quad_10x10",
                                                        Q2 = "quad_0x10"))) |>
  dplyr::rename(observations = damage_note) |>
  dplyr::select(dplyr::all_of(names(caetetus)))

assis <- dplyr::bind_rows(assisbig, assis1) |>
  dplyr::select(dplyr::all_of(names(caetetus)))

# Remove empty heights, then keep the most recent record of each num_tag
clean_heights <- function(df) {
  df |>
    dplyr::mutate(date = to_date(date),
                  dplyr::across(dplyr::any_of(c("DBHmax", "Hmax", "new_DBH",
                                                "H_Vertex_m", "H_Vertex_m2",
                                                "H_Vertex_mean")), as.numeric)) |>
    dplyr::filter(!is.na(H_Vertex_m)) |>
    dplyr::arrange(num_tag, dplyr::desc(date)) |>
    dplyr::distinct(num_tag, .keep_all = TRUE)
}

# Carlos Botelho
carlosbothelos <- readxl::read_excel(
  here::here("data", "raw-data", "carlosbothelos.xlsx"),
  sheet = "Sheet1", col_types = "text"
)

carlosbothelos <- clean_heights(carlosbothelos)
assis <- clean_heights(assis)
caetetus <- clean_heights(caetetus)



# Save cleaned field datasets
writexl::write_xlsx(
  assis,
  here::here("data", "derived-data", "assis_clean.xlsx")
)

writexl::write_xlsx(
  caetetus,
  here::here("data", "derived-data", "caetetus_clean.xlsx")
)

writexl::write_xlsx(
  carlosbothelos,
  here::here("data", "derived-data", "carlosbothelos_clean.xlsx")
)

# Reclassify height strata for Assis only
assis_reclassified <- assis |>
  dplyr::filter(stem_form == "straight")

q.breaks <- c(1.5, 7.5, 10, 12.5, Inf)

assis_reclassified$stratum <- cut(
  assis_reclassified$Hmax,
  breaks = q.breaks,
  include.lowest = TRUE,
  labels = c("S1", "S2", "S3", "S4")
)
# Random subsampling of stratified trees
set.seed(123)

assis_stratified <- assis_reclassified |>
  dplyr::filter(sample_type == "stratified",
                !is.na(stratum)) |>
  dplyr::group_by(stratum) |>
  dplyr::group_modify(~ dplyr::slice_sample(
    .x, n = min(50, nrow(.x))
  )) |>
  dplyr::ungroup()

# Retain all tall_extra trees
assis_tall_extra <- assis_reclassified |>
  dplyr::filter(sample_type == "tall_extra")

# Combine the two samples
assis_reclassified <- dplyr::bind_rows(
  assis_stratified,
  assis_tall_extra
)

# Check final sample distribution
table(assis_reclassified$stratum,
      assis_reclassified$sample_type)

nrow(assis_reclassified)

# Save reclassified and subsampled dataset
writexl::write_xlsx(
  assis_reclassified,
  here::here("data", "derived-data", "assis_reclassified.xlsx")
)

# Check the new sample distribution
table(
  assis_reclassified$stratum,
  assis_reclassified$sample_type,
  useNA = "ifany"
)

# Check that no trees have been removed
nrow(assis)
nrow(assis_reclassified)

# Save reclassified dataset
writexl::write_xlsx(
  assis_reclassified,
  here::here("data", "derived-data", "assis_reclassified.xlsx")
)
