# Shared input, identifier and output utilities.
base_dir <- normalizePath(Sys.getenv("CRI_ROOT", unset = "."), mustWork = TRUE)
data_dir <- file.path(base_dir, "data")
output_dir <- Sys.getenv("CRI_OUTPUT_DIR", unset = file.path(base_dir, "results"))
ids <- c("TOWNCODE", "City", "District Chinese Name", "District")
public_ids <- c("TOWNCODE", "City", "District_Chinese", "District")
expected <- c("Taipei" = 12L, "New Taipei City" = 29L, "Taoyuan" = 13L,
              "Taichung" = 29L, "Tainan" = 37L, "Kaohsiung" = 38L)

require_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
}
require_cols <- function(d, cols) {
  missing <- setdiff(cols, names(d))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
}
numcheck <- function(d, cols) {
  require_cols(d, cols)
  for (nm in cols) if (!is.numeric(d[[nm]]) || any(!is.finite(d[[nm]])))
    stop("Invalid numeric column: ", nm)
}
read_csv <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path)
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                fileEncoding = "UTF-8-BOM", na.strings = c("", "NA"))
  if ("TOWNCODE" %in% names(d)) d$TOWNCODE <- as.character(d$TOWNCODE)
  d
}
validate_districts <- function(d) {
  require_cols(d, public_ids)
  stopifnot(nrow(d) == 158L, !anyNA(d[public_ids]),
            all(nzchar(d$TOWNCODE)), !anyDuplicated(d$TOWNCODE),
            setequal(unique(d$City), names(expected)),
            all(as.integer(table(factor(d$City, levels = names(expected)))) == expected))
  invisible(d)
}
align_districts <- function(ref, d) {
  validate_districts(ref)
  validate_districts(d)
  stopifnot(setequal(ref$TOWNCODE, d$TOWNCODE))
  d <- d[match(ref$TOWNCODE, d$TOWNCODE), , drop = FALSE]
  stopifnot(all(vapply(public_ids, function(nm) all(ref[[nm]] == d[[nm]]), logical(1))))
  d
}
# Population-SD standardization; min-max normalization.
z <- function(x) {
  s <- sqrt(mean((x - mean(x))^2))
  stopifnot(is.finite(s), s > 0)
  (x - mean(x)) / s
}
mm <- function(x) {
  stopifnot(all(is.finite(x)), diff(range(x)) > 0)
  (x - min(x)) / diff(range(x))
}
check_close <- function(x, y, label, tol = 1e-8) {
  if (length(x) != length(y) || any(!is.finite(x)) || any(!is.finite(y)) ||
      max(abs(x - y)) > tol) stop("Source mismatch: ", label)
  invisible(TRUE)
}
# City and Chinese district name retain the original deterministic tie order.
key <- function(d) paste(d$City, d[["District Chinese Name"]], sep = "|")
match_rows <- function(ref, d) {
  a <- as.character(ref$TOWNCODE)
  b <- as.character(d$TOWNCODE)
  stopifnot(!anyNA(a), !anyNA(b), !anyDuplicated(a), !anyDuplicated(b), setequal(a, b))
  d <- d[match(a, b), , drop = FALSE]
  stopifnot(all(key(ref) == key(d)), all(ref$District == d$District))
  d
}
cls <- function(x) as.character(cut(x, c(-Inf, .25, .5, .75, Inf),
  labels = c("Low", "Moderate", "High", "Very High"), right = FALSE))

# Output workbooks remain local; full-model outputs may disclose excluded inputs.
result_file <- function(code) file.path(output_dir, paste0(sprintf("%02d", as.integer(code)), ".Results.xlsx"))
export <- function(tables, code) {
  require_packages("openxlsx")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  openxlsx::write.xlsx(tables, result_file(code), overwrite = TRUE, asTable = FALSE)
  message("Saved ", basename(result_file(code)))
  invisible(tables)
}
read_result <- function(code, sheet) {
  require_packages("readxl")
  path <- result_file(code)
  if (!file.exists(path)) stop("Run analysis ", code, " first: ", basename(path))
  d <- as.data.frame(readxl::read_excel(path, sheet = sheet, .name_repair = "minimal"),
                     check.names = FALSE)
  if ("TOWNCODE" %in% names(d)) d$TOWNCODE <- as.character(d$TOWNCODE)
  d
}
read66 <- function(sheet) read_result(66, sheet)

public_map <- c(
  "LST_z" = "LST_JJA_2022_2024_C_z",
  "Air_Temp_z" = "Air_Temp_JJA_2022_C_z",
  "Storm Surge (m)_z" = "Storm_Surge_2024_m_z",
  "SSH (m)_z" = "SSH_2019_2024_m_z",
  "Dought_z" = "Drought_Index_1960_2024_z",
  "HAP1_PM25_AnnualMean_ugm3" = "PM25_AnnualMean_2022_2025_ug_m3_z",
  "HAP2_PM25_Exceedance_Pct" = "PM25_Exceedance_2022_2025_pct_z",
  "HAP3_O3_JJA_MDA8Mean_ppb" = "O3_JJA_MDA8_Mean_2022_2025_ppb_z",
  "HAP4_O3_JJA_Exceedance_Pct" = "O3_JJA_Exceedance_2022_2025_pct_z",
  "Population Density (per km2)_z" = "Population_Density_2023_per_km2_z",
  "Housing Units/km2_z" = "Housing_Unit_Density_2023Q4_per_km2_z",
  "Proportion of population over age 65_z" = "Age65plus_2023_pct_z",
  "Proportion of population Under 5_z" = "Under5_2023_pct_z",
  "Proportion of population that is Women_z" = "Female_2023_pct_z",
  "Proportion of population living below poverty line_z" = "Poverty_2023_pct_z",
  "Proportion of population over age 65 living alone_z" = "Age65plus_Living_Alone_2023_pct_z",
  "Proportion of population disabilities_z" = "Disability_2023_pct_z",
  "LHS_Invert_z" = "Low_Educational_Attainment_2023_pct_inverted_z"
)
restricted_map <- c(
  "Coastal Erosion (m2)_z" = "Coastal_Erosion_z",
  "Proportion of heart disease population_z" = "Heart_Disease_z",
  "Proportion of diabetes population_z" = "Diabetes_z",
  "Health Care Facilities Density per 10,000 population_z" = "Health_Care_Facility_Density_z"
)
indicator_order <- c("LST_z", "Air_Temp_z", "Storm Surge (m)_z", "Coastal Erosion (m2)_z", "SSH (m)_z", "Dought_z", "HAP1_PM25_AnnualMean_ugm3", "HAP2_PM25_Exceedance_Pct", "HAP3_O3_JJA_MDA8Mean_ppb", "HAP4_O3_JJA_Exceedance_Pct", "Population Density (per km2)_z", "Housing Units/km2_z", "Proportion of population over age 65_z", "Proportion of population Under 5_z", "Proportion of population that is Women_z", "Proportion of population living below poverty line_z", "Proportion of population over age 65 living alone_z", "Proportion of population disabilities_z", "Proportion of heart disease population_z", "Proportion of diabetes population_z", "LHS_Invert_z", "Health Care Facilities Density per 10,000 population_z")

load_cri_inputs <- function() {
  A <- read_csv(file.path(data_dir, "District_Indicators_Zscore.csv"))
  validate_districts(A)
  numcheck(A, unname(public_map))
  B <- align_districts(A, read_csv(file.path(data_dir, "Supporting_Data.csv")))
  # Authorized inputs must be supplied separately; do not impute or drop indicators.
  path <- Sys.getenv("CRI_RESTRICTED_INPUT", unset = "")
  if (!nzchar(path) || !file.exists(path))
    stop("Full 22-indicator analysis requires authorized inputs. Set CRI_RESTRICTED_INPUT to a local CSV; see README_Run.txt.")
  R <- read_csv(path)
  require_cols(R, c("TOWNCODE", unname(restricted_map)))
  stopifnot(nrow(R) == 158L, !anyNA(R$TOWNCODE), !anyDuplicated(R$TOWNCODE),
            setequal(A$TOWNCODE, R$TOWNCODE))
  R <- R[match(A$TOWNCODE, R$TOWNCODE), , drop = FALSE]
  numcheck(R, unname(restricted_map))
  O <- A[public_ids]
  names(O) <- ids
  for (nm in names(public_map)) O[[nm]] <- A[[public_map[[nm]]]]
  for (nm in names(restricted_map)) O[[nm]] <- R[[restricted_map[[nm]]]]
  O <- O[c(ids, indicator_order)]
  # Preserve the original order of all 22 standardized columns.
  stopifnot(max(abs(colMeans(O[indicator_order]))) < 1e-8,
            max(abs(vapply(O[indicator_order], function(x) sqrt(mean((x-mean(x))^2)), numeric(1)) - 1)) < 1e-8)
  list(A = O, B = B)
}

load_baseline <- function() {
  O <- read66("CRI_Original")
  stopifnot(nrow(O) == 158L, !anyNA(O[ids]), !anyDuplicated(O$TOWNCODE))
  U <- match_rows(O, read66("CRI_BuiltUp"))
  cols <- c(Hcol, Ecol, Scol, Acol, Lcol, Vcol, Rcol, Rawcol)
  numcheck(O, cols)
  numcheck(U, cols)
  list(O = O, U = U, QA = match_rows(O, read66("Spatial_QA")))
}
Hcol <- "Multi_Hazard_Hybrid"
Ecol <- "Exposure_Hybrid_Norm"
Scol <- "Sensitivity_Hybrid_Norm"
Acol <- "Adaptive_Capacity_Hybrid_Norm"
Lcol <- "AC_Lack_Hybrid"
Vcol <- "Vulnerability_Hybrid"
Rcol <- "CRI_Hybrid_Norm"
Rawcol <- "CRI_Hybrid_Raw"
