# Station-level leave-one-out cross-validation of annual IDW estimates.
# Public inputs: station-year CSV and district raw CSV. Reproduces Table S13.
source(file.path(Sys.getenv("CRI_ROOT", unset = "."), "scripts", "common.R"))
require_packages(c("sf", "openxlsx"))
input_file <- file.path(data_dir, "Air_Pollution_LOOCV_Input.csv")
district_file <- file.path(data_dir, "District_Indicators_Raw.csv")
sf::sf_use_s2(FALSE)
years <- 2022:2025
target_crs <- 3826L
IDW_POWER <- 2
IDW_NMAX <- 5L
IDW_USE_CITY_ONLY <- FALSE  # pooled eligible stations across six cities
city_names <- c("New Taipei", "Taipei", "Taoyuan", "Taichung", "Tainan", "Kaohsiung")

hap_vars <- c("HAP1_PM25_AnnualMean_ugm3", "HAP2_PM25_Exceedance_Pct",
              "HAP3_O3_JJA_MDA8Mean_ppb", "HAP4_O3_JJA_Exceedance_Pct")
metric <- data.frame(
  Indicator = paste0("HAP", 1:4), Variable = hap_vars,
  Description = c("PM2.5 annual mean concentration", "PM2.5 exceedance frequency",
                  "Summer O3 MDA8 mean concentration", "Summer O3 exceedance frequency"),
  Error_Unit = c("ug/m3", "percentage points", "ppb", "percentage points"),
  stringsAsFactors = FALSE
)

# 1b. Read final district-level raw values for the spatial-variability benchmark.
# Explicit mapping: district CSV uses different names from Code 03's station RDS.
district_vars <- c(
  "PM25_AnnualMean_2022_2025_ug_m3", "PM25_Exceedance_2022_2025_pct",
  "O3_JJA_MDA8_Mean_2022_2025_ppb", "O3_JJA_Exceedance_2022_2025_pct"
)
district_data <- read_csv(district_file)
needed_district <- c("TOWNCODE", "City", district_vars)
if (!all(needed_district %in% names(district_data))) {
  stop("Missing district CSV columns: ",
       paste(setdiff(needed_district, names(district_data)), collapse = ", "))
}
# Station data use "New Taipei"; the district CSV and Code 66 use
# "New Taipei City". Harmonize names in memory ONLY; never edit either input.
district_city <- trimws(as.character(district_data$City))
district_city[district_city == "New Taipei City"] <- "New Taipei"
district_codes <- trimws(as.character(district_data$TOWNCODE))
expected_district_counts <- c("New Taipei" = 29L, "Taipei" = 12L,
                              "Taoyuan" = 13L, "Taichung" = 29L,
                              "Tainan" = 37L, "Kaohsiung" = 38L)
actual_district_counts <- table(factor(district_city, levels = names(expected_district_counts)))
if (nrow(district_data) != 158L || anyNA(district_codes) ||
    any(!grepl("^[0-9]{8}$", district_codes)) || anyDuplicated(district_codes)) {
  stop("District ID check failed: expected 158 unique eight-digit TOWNCODEs. File: ", district_file)
}
if (anyNA(district_city) || !setequal(unique(district_city), names(expected_district_counts)) ||
    !all(as.integer(actual_district_counts) == unname(expected_district_counts))) {
  print(table(district_city, useNA = "ifany"))
  stop("District city/count check failed. See city counts above. File: ", district_file)
}
message("District QA: PASS (158 unique districts, six municipalities).")
for (v in district_vars) {
  if (!is.numeric(district_data[[v]]) || any(!is.finite(district_data[[v]]))) {
    stop("Missing or nonnumeric district values: ", v)
  }
}
district_stats <- data.frame(
  Indicator = metric$Indicator, Variable = metric$Variable,
  District_Variable = district_vars, Error_Unit = metric$Error_Unit,
  N_Districts = nrow(district_data),
  District_Mean = vapply(district_data[district_vars], mean, numeric(1)),
  District_SD = vapply(district_data[district_vars], stats::sd, numeric(1)),
  row.names = NULL, stringsAsFactors = FALSE
)
if (any(!is.finite(district_stats$District_SD) | district_stats$District_SD <= 0)) {
  stop("District SD must be finite and positive for all four HAP indicators.")
}

station_data <- read_csv(input_file)
numcheck(station_data, c("Easting_m", "Northing_m"))
station_hap_sf <- sf::st_as_sf(station_data, coords = c("Easting_m", "Northing_m"),
                               crs = target_crs, remove = FALSE)
required <- c("Year", "City", "Station", hap_vars)
if (!all(required %in% names(station_hap_sf))) {
  stop("Missing columns: ", paste(setdiff(required, names(station_hap_sf)), collapse = ", "))
}
if (is.na(sf::st_crs(station_hap_sf))) stop("Missing station CRS. Check station input.")
station_hap_sf$Year <- suppressWarnings(as.integer(as.character(station_hap_sf$Year)))
station_hap_sf$City <- as.character(station_hap_sf$City)
station_hap_sf$Station <- as.character(station_hap_sf$Station)
# Unmatched location records from station indicator dataset can have NA Year. district IDW model excludes them.
station_hap_sf <- station_hap_sf[station_hap_sf$Year %in% years, ]
if (!nrow(station_hap_sf)) stop("No station-year records found for 2022-2025.")
if (anyNA(station_hap_sf$City) || any(!station_hap_sf$City %in% city_names) ||
    anyNA(station_hap_sf$Station) || any(!nzchar(trimws(station_hap_sf$Station)))) {
  stop("Unexpected city or missing station identifier. Check station input.")
}
for (v in hap_vars) {
  if (!is.numeric(station_hap_sf[[v]])) stop("Non-numeric HAP column: ", v)
  if (any(is.infinite(station_hap_sf[[v]]))) stop("Infinite HAP values: ", v)
}
# Same join keys used in station indicator dataset; a station-year must not occur twice.
keys <- sf::st_drop_geometry(station_hap_sf)[, c("Year", "City", "Station")]
if (anyDuplicated(keys)) {
  print(keys[duplicated(keys) | duplicated(keys, fromLast = TRUE), , drop = FALSE])
  stop("Duplicate station-year records. Resolve source ambiguity before LOOCV; no automatic deduplication.")
}
station_hap_sf$Station_ID <- paste(station_hap_sf$City, station_hap_sf$Station, sep = " | ")
station_hap_sf <- sf::st_transform(station_hap_sf, target_crs)
if (any(sf::st_is_empty(station_hap_sf)) ||
    any(as.character(sf::st_geometry_type(station_hap_sf)) != "POINT")) stop("Station geometries must be non-empty POINTs.")
xy <- sf::st_coordinates(station_hap_sf)
if (any(!is.finite(xy[, 1:2]))) stop("Invalid station coordinates.")

# 3. Annual LOOCV: same IDW algorithm as Code 04 -----------------------
# For each year and indicator, use the same nonmissing station pool.
# Remove the focal station from the pool BEFORE sorting distances.
# Preserve the original exact-zero-distance and <5-neighbour behaviour.
# No extra station-type or minimum-valid-day filter is applied.
validate_one <- function(y, k) {
  v <- metric$Variable[k]
  s <- station_hap_sf[station_hap_sf$Year == y & !is.na(station_hap_sf[[v]]), ]
  n <- nrow(s)
  if (n < 2L) stop("Too few eligible stations for LOOCV: ", y, " / ", v, " (n=", n, ")")
  dist_m <- matrix(as.numeric(sf::st_distance(s, s)), nrow = n, ncol = n)
  if (any(!is.finite(dist_m))) stop("Invalid distance matrix: ", y, " / ", v)
  obs <- s[[v]]
  pred <- rep(NA_real_, n)
  n_training <- n_used <- n_zero <- integer(n)
  nearest_m <- farthest_used_m <- rep(NA_real_, n)
  neighbour_ids <- rep("", n)
  for (i in seq_len(n)) {
    candidates <- setdiff(seq_len(n), i)
    if (IDW_USE_CITY_ONLY) candidates <- candidates[s$City[candidates] == s$City[i]]
    n_training[i] <- length(candidates)
    if (!length(candidates)) next
    d <- dist_m[i, candidates]
    nearest_m[i] <- min(d)
    n_zero[i] <- sum(d == 0)
    if (any(d == 0)) {
      # Original district IDW model returns first nearest observation at exact zero distance.
      j <- candidates[which.min(d)]
      pred[i] <- obs[j]
    } else {
      j <- candidates[order(d)[seq_len(min(IDW_NMAX, length(d)))]]
      w <- 1 / dist_m[i, j]^IDW_POWER
      pred[i] <- sum(w * obs[j]) / sum(w)
    }
    n_used[i] <- length(j)
    farthest_used_m[i] <- max(dist_m[i, j])
    neighbour_ids[i] <- paste(s$Station_ID[j], collapse = "; ")
  }
  if (any(!is.finite(pred))) stop("Incomplete LOOCV predictions: ", y, " / ", v)
  pos <- sf::st_coordinates(s)
  result <- data.frame(
    Year = y, Indicator = metric$Indicator[k], Variable = v,
    Description = metric$Description[k], Error_Unit = metric$Error_Unit[k],
    City = s$City, Station = s$Station, Station_ID = s$Station_ID,
    Easting_m = pos[, 1], Northing_m = pos[, 2],
    Observed = obs, Predicted = pred, Error = pred - obs,
    Absolute_Error = abs(pred - obs), Squared_Error = (pred - obs)^2,
    N_Training_Stations = n_training, N_Neighbours_Used = n_used,
    N_Zero_Distance_Other_Stations = n_zero,
    Nearest_Distance_m = nearest_m, Farthest_Used_Distance_m = farthest_used_m,
    Neighbour_Station_IDs = neighbour_ids, stringsAsFactors = FALSE
  )
  for (a in c("SiteType", "N_PM25_Valid_Days", "N_O3_Valid_Days", "N_O3_JJA_Valid_Days")) {
    if (a %in% names(s)) result[[a]] <- s[[a]]
  }
  message(y, " | ", metric$Indicator[k], " | eligible stations: ", n,
          " | RMSE: ", format(sqrt(mean(result$Squared_Error)), digits = 5),
          " | MAE: ", format(mean(result$Absolute_Error), digits = 5))
  result
}

pieces <- list()
for (y in years) for (k in seq_len(nrow(metric))) {
  pieces[[length(pieces) + 1L]] <- validate_one(y, k)
}
cv <- do.call(rbind, pieces)
rownames(cv) <- NULL
stopifnot(!anyDuplicated(cv[, c("Year", "Indicator", "Station_ID")]),
          all(is.finite(cv$Observed)), all(is.finite(cv$Predicted)))

# 4. Error summaries in ORIGINAL physical units ------------------------
# Annual: one held-out station prediction per eligible station.
# Pooled: one equally weighted prediction per eligible station-year;
# RMSE is sqrt(mean(all squared errors)), NOT mean of annual RMSEs.
# Unique station count is distinct from number of station-year predictions.
# These errors measure annual station-level spatial interpolation, not direct
# validation of four-year district averages or of the composite CRI.
# Predictive R2 relative to year-specific observed means, not cor(obs,pred)^2.
# Pooled R2 uses summed SSE and summed within-year SST, not mean annual R2.
summary_row <- function(d, period) {
  counts <- table(d$Year)
  sse <- sum(d$Squared_Error)
  within_year_mean <- ave(d$Observed, d$Year, FUN = mean)
  sst_within <- sum((d$Observed - within_year_mean)^2)
  r2_within <- if (sst_within > 0) 1 - sse / sst_within else NA_real_
  data.frame(
    Period = as.character(period), Indicator = d$Indicator[1],
    Variable = d$Variable[1], Description = d$Description[1], Error_Unit = d$Error_Unit[1],
    N_Unique_Stations = length(unique(d$Station_ID)), N_Station_Year_Pairs = nrow(d),
    N_Years = length(counts), Min_Stations_Per_Year = min(counts),
    Max_Stations_Per_Year = max(counts),
    RMSE = sqrt(mean(d$Squared_Error)), MAE = mean(d$Absolute_Error),
    Mean_Error = mean(d$Error), Observed_Mean = mean(d$Observed),
    Predicted_Mean = mean(d$Predicted),
    SSE = sse, SST_Within_Year = sst_within, R2_Within_Year = r2_within,
    N_Colocated_Holdouts = sum(d$N_Zero_Distance_Other_Stations > 0),
    N_Holdouts_With_Fewer_Than_5_Training_Stations = sum(d$N_Training_Stations < IDW_NMAX),
    stringsAsFactors = FALSE
  )
}
annual <- do.call(rbind, lapply(years, function(y) {
  do.call(rbind, lapply(metric$Indicator, function(k) {
    summary_row(cv[cv$Year == y & cv$Indicator == k, ], y)
  }))
}))
pooled <- do.call(rbind, lapply(metric$Indicator, function(k) {
  summary_row(cv[cv$Indicator == k, ], "2022-2025")
}))
# District SD is a benchmark for the pooled annual LOOCV errors, NOT a
# direct estimate of the error of a four-year district mean.
idx <- match(pooled$Indicator, district_stats$Indicator)
pooled$N_Districts <- district_stats$N_Districts[idx]
pooled$District_SD <- district_stats$District_SD[idx]
pooled$RMSE_SD_Ratio <- pooled$RMSE / pooled$District_SD

# Additional check requested by Reviewer 2: matched four-year station means.
# Only stations with all four annual observed/predicted pairs are included.
# This averages annual predictions; it is not a new four-year IDW fit.
four_year_parts <- lapply(metric$Indicator, function(k) {
  d <- cv[cv$Indicator == k, ]
  by_station <- split(d, d$Station_ID)
  complete <- Filter(function(z) nrow(z) == length(years) &&
                       setequal(z$Year, years), by_station)
  if (!length(complete)) stop("No complete four-year stations for ", k)
  do.call(rbind, lapply(complete, function(z) {
    data.frame(Indicator = k, Station_ID = z$Station_ID[1],
               City = z$City[1], Station = z$Station[1],
               N_Years = nrow(z), Observed_Mean = mean(z$Observed),
               Predicted_Mean = mean(z$Predicted), stringsAsFactors = FALSE)
  }))
})
four_year_pairs <- do.call(rbind, four_year_parts)
rownames(four_year_pairs) <- NULL
four_year_pairs$Error <- four_year_pairs$Predicted_Mean - four_year_pairs$Observed_Mean
four_year_summary <- do.call(rbind, lapply(metric$Indicator, function(k) {
  d <- four_year_pairs[four_year_pairs$Indicator == k, ]
  i <- match(k, district_stats$Indicator)
  rmse <- sqrt(mean(d$Error^2))
  data.frame(Indicator = k, Description = metric$Description[i],
             Error_Unit = metric$Error_Unit[i], N_Complete_Stations = nrow(d),
             RMSE_4Year = rmse, MAE_4Year = mean(abs(d$Error)),
             District_SD = district_stats$District_SD[i],
             RMSE_SD_Ratio_4Year = rmse / district_stats$District_SD[i],
             stringsAsFactors = FALSE)
}))

# Optional city breakdown by location of the held-out station; training remains pooled.
# City R2 uses the year-specific means of held-out stations in that city.
city_parts <- split(cv, list(cv$Indicator, cv$City), drop = TRUE)
city_summary <- do.call(rbind, lapply(city_parts, function(d) {
  cbind(City = d$City[1], summary_row(d, "2022-2025"))
}))
station_counts <- unique(cv[, c("Year", "Indicator", "City", "Station", "Station_ID")])
city_counts <- as.data.frame(with(station_counts, table(Year, Indicator, City)), stringsAsFactors = FALSE)
names(city_counts)[4] <- "N_Eligible_Stations"
# Explicit zero rows for cities with no eligible stations for an indicator/year.
count_grid <- expand.grid(Year = years, Indicator = metric$Indicator, City = city_names, stringsAsFactors = FALSE)
city_counts$Year <- as.integer(as.character(city_counts$Year))
city_counts <- merge(count_grid, city_counts, by = c("Year", "Indicator", "City"), all.x = TRUE, sort = FALSE)
city_counts$N_Eligible_Stations[is.na(city_counts$N_Eligible_Stations)] <- 0L
city_counts <- city_counts[order(city_counts$Year, city_counts$Indicator, match(city_counts$City, city_names)), ]
main_table <- pooled[, c("Description", "Error_Unit", "N_Unique_Stations", "N_Station_Year_Pairs",
                         "Min_Stations_Per_Year", "Max_Stations_Per_Year", "RMSE", "MAE",
                         "R2_Within_Year", "District_SD", "RMSE_SD_Ratio")]

# Compact Table S13 in manuscript order. Keep full precision in the other sheets.
table_s13 <- main_table[, c("Description", "Error_Unit", "RMSE", "MAE",
                             "R2_Within_Year", "District_SD", "RMSE_SD_Ratio")]
num_cols <- c("RMSE", "MAE", "R2_Within_Year", "District_SD", "RMSE_SD_Ratio")
table_s13[num_cols] <- lapply(table_s13[num_cols], round, digits = 3)

# QA against the original published Round 2 Table S13 (three decimals).
# Reference values are checks only; no calculation uses them as input.
qa_round2 <- data.frame(Indicator = metric$Indicator,
                        N_Stations_Expected = 46L, N_Pairs_Expected = 182L,
                        RMSE_Round2 = c(1.761, 1.382, 4.834, 3.256),
                        MAE_Round2 = c(1.370, 0.778, 3.421, 2.159),
                        N_Stations_Current = pooled$N_Unique_Stations,
                        N_Pairs_Current = pooled$N_Station_Year_Pairs,
                        RMSE_Current = round(pooled$RMSE, 3),
                        MAE_Current = round(pooled$MAE, 3))
qa_round2$Match <- with(qa_round2, N_Stations_Expected == N_Stations_Current &
                         N_Pairs_Expected == N_Pairs_Current &
                         abs(RMSE_Round2 - RMSE_Current) < 1e-10 &
                         abs(MAE_Round2 - MAE_Current) < 1e-10)
if (!all(qa_round2$Match)) warning("Results differ from Round 2 Table S13; review QA_Round2 before reporting.")

# Internal QA: ensure full annual coverage, counts agree and RMSE >= MAE.
stopifnot(nrow(annual) == 16L, nrow(pooled) == 4L,
          sum(annual$N_Station_Year_Pairs) == nrow(cv),
          sum(pooled$N_Station_Year_Pairs) == nrow(cv),
          sum(city_counts$N_Eligible_Stations) == nrow(cv),
          all(annual$RMSE + 1e-12 >= annual$MAE),
          all(pooled$RMSE + 1e-12 >= pooled$MAE),
          all(cv$N_Neighbours_Used >= 1L & cv$N_Neighbours_Used <= IDW_NMAX))
if (any(cv$N_Zero_Distance_Other_Stations > 0)) {
  warning("Co-located distinct stations detected; original Code 04 zero-distance rule retained. Review QA_Colocated before reporting LOOCV.")
}
if (any(cv$N_Training_Stations < IDW_NMAX)) warning("Some holdouts have fewer than five training stations; original fallback retained.")

stopifnot(all(is.finite(pooled$R2_Within_Year)),
          all(pooled$R2_Within_Year <= 1 + 1e-12),
          all(is.finite(pooled$RMSE_SD_Ratio)),
          all(four_year_pairs$N_Years == length(years)))

method_notes <- data.frame(
  Item = c("Input", "Scope", "Temporal design", "CRS", "Distance", "IDW power", "Maximum neighbours",
           "Station pool", "Eligibility", "Holdout", "Exact zero distance", "Fewer than five stations",
           "RMSE", "MAE", "Error sign", "Pooled summary", "Station counts", "Exceedance units",
           "Interpretation", "Existing outputs", "Source file MD5", "Run timestamp"),
  Description = c(basename(input_file), "Six special municipalities; four original HAP indicators",
                  "Separate LOOCV for each indicator in each year 2022-2025", as.character(target_crs),
                  "Projected Euclidean distance in metres (TWD97 / TM2 zone 121)",
                  as.character(IDW_POWER), as.character(IDW_NMAX),
                  if (IDW_USE_CITY_ONLY) "Same city only" else "Pooled across all six municipalities, not city-restricted",
                  "Nonmissing original annual station-level HAP; no new filtering", "One station-year held out at a time within its year and indicator",
                  "Use first nearest remaining observation at zero distance, matching the original district IDW model; flag co-located stations",
                  "Use all available remaining observations if fewer than five, matching the original district IDW model",
                  "sqrt(mean((predicted - observed)^2))", "mean(abs(predicted - observed))", "Predicted minus observed",
                  "Pool annual station-year residuals with equal weight; do not average annual RMSEs",
                  "Unique station identities across years and separate station-year prediction counts",
                  "Percentage points, not relative percent error",
                  "Station-level interpolation cross-validation; not independent district-level or CRI outcome validation",
                  "Public inputs are read-only; no district indicators recalculated or replaced",
                  unname(tools::md5sum(input_file)), format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  stringsAsFactors = FALSE
)

method_notes <- rbind(method_notes, data.frame(
  Item = c("District input", "District file MD5", "District city labels", "Within-year predictive R2",
           "District SD", "RMSE/SD", "Four-year station means", "Round 2 QA"),
  Description = c(basename(district_file), unname(tools::md5sum(district_file)),
                  "New Taipei City harmonized to New Taipei in memory for QA only; input unchanged",
                  "1 - sum squared LOOCV errors / sum squared deviations from year-specific observed means; can be negative; not squared correlation",
                  "Sample SD (n-1) of 2022-2025 raw indicator means across 158 districts",
                  "Pooled station-year RMSE divided by district SD; scale comparison only, not district-level validation",
                  "Average observed and predicted values separately for each station with all four years; calculate RMSE across matched station means",
                  "Compare rounded RMSE and MAE and prediction counts against original Table S13; review QA_Round2"),
  stringsAsFactors = FALSE
))

# Export one workbook using the repository's existing naming convention.
export(list(
  Summary_2022_2025 = main_table, Annual_LOOCV = annual, Pooled_LOOCV = pooled,
  Station_Counts_City_Year = city_counts, City_LOOCV = city_summary,
  Station_Predictions = cv, Eligible_Station_List = station_counts,
  QA_Colocated = cv[cv$N_Zero_Distance_Other_Stations > 0, ],
  Method_Notes = method_notes, Table_S13_Revised = table_s13,
  District_Variability = district_stats, Four_Year_Station_Means = four_year_summary,
  Four_Year_Station_Pairs = four_year_pairs, QA_Round2 = qa_round2), 6)
print(table_s13, row.names = FALSE)
print(four_year_summary, row.names = FALSE)
cat("Baseline Table S13 QA: ", if (all(qa_round2$Match)) "PASS" else "CHECK REQUIRED", "\n", sep = "")
