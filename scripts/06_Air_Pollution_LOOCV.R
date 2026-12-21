# Leave-one-out cross-validation of annual station-level IDW estimates.
source(file.path(Sys.getenv("CRI_ROOT", unset = "."), "scripts", "common.R"))
require_packages(c("sf", "openxlsx"))
input_file <- file.path(data_dir, "Air_Pollution_LOOCV_Input.csv")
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

# 3. Annual LOOCV: same IDW algorithm as district IDW model -----------------------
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
summary_row <- function(d, period) {
  counts <- table(d$Year)
  data.frame(
    Period = as.character(period), Indicator = d$Indicator[1],
    Variable = d$Variable[1], Description = d$Description[1], Error_Unit = d$Error_Unit[1],
    N_Unique_Stations = length(unique(d$Station_ID)), N_Station_Year_Pairs = nrow(d),
    N_Years = length(counts), Min_Stations_Per_Year = min(counts),
    Max_Stations_Per_Year = max(counts),
    RMSE = sqrt(mean(d$Squared_Error)), MAE = mean(d$Absolute_Error),
    Mean_Error = mean(d$Error), Observed_Mean = mean(d$Observed),
    Predicted_Mean = mean(d$Predicted),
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
                         "Min_Stations_Per_Year", "Max_Stations_Per_Year", "RMSE", "MAE")]

# Internal QA: ensure full annual coverage, counts agree and RMSE >= MAE.
stopifnot(nrow(annual) == 16L, nrow(pooled) == 4L,
          sum(annual$N_Station_Year_Pairs) == nrow(cv),
          sum(pooled$N_Station_Year_Pairs) == nrow(cv),
          sum(city_counts$N_Eligible_Stations) == nrow(cv),
          all(annual$RMSE + 1e-12 >= annual$MAE),
          all(pooled$RMSE + 1e-12 >= pooled$MAE),
          all(cv$N_Neighbours_Used >= 1L & cv$N_Neighbours_Used <= IDW_NMAX))
if (any(cv$N_Zero_Distance_Other_Stations > 0)) {
  warning("Co-located distinct stations detected; original district IDW model zero-distance rule retained. Review QA_Colocated before reporting LOOCV.")
}
if (any(cv$N_Training_Stations < IDW_NMAX)) warning("Some holdouts have fewer than five training stations; original fallback retained.")

export(list(Summary_2022_2025 = main_table, Annual_LOOCV = annual,
            Station_Predictions = cv), 6)
