# Ozone-specific conditional rank sensitivity (administrative-area CRI).
# Reproduces Table S7(b) using full authorized 22-indicator inputs and results of Codes 06 and 66.
# No restricted values are embedded; all full-model inputs and outputs must remain local.
source(file.path(Sys.getenv("CRI_ROOT", unset = "."), "scripts", "common.R"))
require_packages(c("readxl", "openxlsx"))
file66 <- result_file(66)
file06 <- result_file(6)
# Retain the exact public district row order (matches the study baseline).
O <- read66("CRI_Original")
D <- match_rows(O, load_cri_inputs()$A)
Q <- match_rows(O, read66("Spatial_QA"))
W <- read66("Weights")
P <- read_result(6, "Pooled_LOOCV")
F <- read_result(6, "Four_Year_Station_Means")
DV <- read_result(6, "District_Variability")
QA06 <- read_result(6, "QA_Round2")
require_cols <- function(d, cols, label = "Input") {
  miss <- setdiff(cols, names(d))
  if (length(miss)) stop(label, ": missing columns: ", paste(miss, collapse = ", "))
}
numcheck <- function(d, cols, label = "Input") {
  require_cols(d, cols, label)
  for (v in cols) if (!is.numeric(d[[v]]) || any(!is.finite(d[[v]]))) stop(label, ": invalid numeric values: ", v)
}
n <- nrow(O)
public_raw <- read_csv(file.path(data_dir, "District_Indicators_Raw.csv"))
validate_districts(public_raw)
stopifnot(identical(as.character(O$TOWNCODE), as.character(public_raw$TOWNCODE)))

stopifnot(n == 158L, !anyDuplicated(O$TOWNCODE), setequal(unique(O$City), names(expected)),
          all(as.integer(table(factor(O$City, levels = names(expected)))) == expected),
          ncol(D) - length(ids) == 22L)
require_cols(Q, "TOWNCODE", "Spatial_QA")
towncode <- trimws(as.character(Q$TOWNCODE))
stopifnot(!anyNA(towncode), all(grepl("^[0-9]{8}$", towncode)), !anyDuplicated(towncode))
numcheck(D, setdiff(names(D), ids), "22 standardized indicators")
require_cols(QA06, c("Indicator", "Match"), "QA_Round2")
stopifnot(nrow(QA06) == 4L, setequal(QA06$Indicator, paste0("HAP", 1:4)),
          all(as.character(QA06$Match) %in% c("TRUE", "True", "1")))

ap <- c("HAP1_PM25_AnnualMean_ugm3", "HAP2_PM25_Exceedance_Pct",
        "HAP3_O3_JJA_MDA8Mean_ppb", "HAP4_O3_JJA_Exceedance_Pct")
heat <- c("LST_z", "Air_Temp_z")
coast <- c("Storm Surge (m)_z", "Coastal Erosion (m2)_z", "SSH (m)_z")
dry <- "Dought_z"
family <- c("Heat", "Coastal", "Drought", "Air Pollution")
family_cols <- c("Heat_Hazard_Norm_R", "Coastal_Hazard_Norm_R", "Drought_Hazard_Norm_R", "AP_Hazard_Norm_R")
Hcol <- "Multi_Hazard_Hybrid"; Ecol <- "Exposure_Hybrid_Norm"; Vcol <- "Vulnerability_Hybrid"
Rcol <- "CRI_Hybrid_Norm"; Rawcol <- "CRI_Hybrid_Raw"
numcheck(D, c(ap, heat, coast, dry), "Hazard indicators")
numcheck(O, c(family_cols, Hcol, Ecol, Vcol, Rcol, Rawcol), "Frozen Code 66 scores")
require_cols(W, c("Scenario", "Component", "Indicator", "Final_Weight"), "Weights")
w <- W[W$Scenario == "Original" & W$Component == "Multi-Hazard", , drop = FALSE]
stopifnot(nrow(w) == 4L, !anyDuplicated(w$Indicator), setequal(w$Indicator, family))
wh <- setNames(w$Final_Weight[match(family, w$Indicator)], family)
stopifnot(all(is.finite(wh)), all(wh >= 0), abs(sum(wh) - 1) < 1e-10,
          max(abs(wh - .25)) < 1e-10)
mm <- function(x) {
  if (any(!is.finite(x)) || diff(range(x)) <= 0) stop("Invalid min-max input")
  (x - min(x)) / diff(range(x))
}
zsd <- function(x) sqrt(mean((x - mean(x))^2))
AP0 <- as.matrix(D[ap])
raw_ap <- c("PM25_AnnualMean_2022_2025_ug_m3", "PM25_Exceedance_2022_2025_pct",
            "O3_JJA_MDA8_Mean_2022_2025_ppb", "O3_JJA_Exceedance_2022_2025_pct")
numcheck(public_raw, raw_ap, "Public raw air pollution")
stopifnot(max(abs(AP0 - vapply(public_raw[raw_ap], z, numeric(n)))) < 1e-8)
# Code 66 uses supplied population-SD standardized HAP values unchanged.
stopifnot(max(abs(colMeans(AP0))) < 1e-8, max(abs(apply(AP0, 2, zsd) - 1)) < 1e-8)
E <- O[[Ecol]]; V <- O[[Vcol]]; H0 <- O[[Hcol]]; CRI0 <- O[[Rcol]]
stopifnot(all(E >= -1e-10 & E <= 1 + 1e-10), all(V >= -1e-10 & V <= 1 + 1e-10))
HF <- as.matrix(O[family_cols]); colnames(HF) <- family
H_fixed <- drop(HF[, family[1:3], drop = FALSE] %*% wh[family[1:3]])
# Keep non-ozone indicators and hazard families unchanged. Repeat AP min-max,
# hazard-family aggregation and final CRI min-max for each perturbed draw.
reconstruct <- function(ap_values) {
  ap_norm <- mm(rowMeans(ap_values))
  h <- H_fixed + unname(wh["Air Pollution"]) * ap_norm
  raw <- h * E * V
  list(AP = ap_norm, H = h, Raw = raw, CRI = mm(raw))
}
b0 <- reconstruct(AP0)
# No-noise QA: verify the actual published baseline, not a newly fitted model.
qa <- data.frame(Check = c("Heat family", "Coastal family", "Drought family", "Air pollution family",
                           "Multi-Hazard", "Raw CRI", "Normalized CRI"),
                 Max_abs_difference = c(max(abs(mm(rowMeans(D[heat])) - HF[, "Heat"])),
                    max(abs(mm(rowMeans(D[coast])) - HF[, "Coastal"])),
                    max(abs(mm(D[[dry]]) - HF[, "Drought"])),
                    max(abs(b0$AP - HF[, "Air Pollution"])), max(abs(b0$H - H0)),
                    max(abs(b0$Raw - O[[Rawcol]])), max(abs(b0$CRI - CRI0))))
qa$Tolerance <- 1e-10
qa$Pass <- qa$Max_abs_difference <= qa$Tolerance
print(qa, row.names = FALSE)
if (!all(qa$Pass)) stop("Baseline reconstruction failed; do not interpret perturbations.")
cat("Baseline QA: PASS (158 districts; frozen Code 66 reconstructed).\n")

# 3. LOOCV error scales, in the original Code 66 z-score units -------------
# Code 06 District_SD uses sample SD (n-1); Code 66 HAP uses population SD.
# Convert denominator to population SD before converting physical RMSE to z units.
# Do not use the rounded Table S13 or add noise to normalized H/CRI directly.
select_ozone <- function(d, label) {
  require_cols(d, "Indicator", label)
  p <- d[d$Indicator %in% c("HAP3", "HAP4"), , drop = FALSE]
  stopifnot(nrow(p) == 2L, !anyDuplicated(p$Indicator))
  p[match(c("HAP3", "HAP4"), p$Indicator), , drop = FALSE]
}
p <- select_ozone(P, "Pooled_LOOCV")
f <- select_ozone(F, "Four_Year_Station_Means")
dv <- select_ozone(DV, "District_Variability")
numcheck(p, c("RMSE", "District_SD", "N_Districts", "N_Station_Year_Pairs"), "Pooled_LOOCV")
numcheck(f, c("RMSE_4Year", "District_SD", "N_Complete_Stations"), "Four_Year_Station_Means")
numcheck(dv, c("District_SD", "N_Districts"), "District_Variability")
stopifnot(all(p$N_Districts == n), all(dv$N_Districts == n), all(p$N_Station_Year_Pairs == 182),
          all(f$N_Complete_Stations == 44), all(p$District_SD > 0),
          max(abs(p$District_SD - f$District_SD)) < 1e-10,
          max(abs(p$District_SD - dv$District_SD)) < 1e-10,
          all(p$Variable == ap[3:4]), all(dv$Variable == ap[3:4]),
          all(p$Error_Unit == f$Error_Unit), all(p$RMSE > 0), all(f$RMSE_4Year > 0))
sd_pop <- p$District_SD * sqrt((n - 1) / n)
# Primary: temporally matched proxy; secondary: larger annual-error stress test.
# Both are conditional sensitivity scales, NOT empirically measured district errors.
scales <- list(Four_year_RMSE = f$RMSE_4Year, Annual_RMSE = p$RMSE)
error_scales <- do.call(rbind, lapply(names(scales), function(s) {
  data.frame(Scenario = s, Indicator = p$Indicator, Variable = ap[3:4], Error_Unit = p$Error_Unit,
             RMSE_Physical = scales[[s]], District_SD_Sample = p$District_SD,
             District_SD_Population = sd_pop, Noise_SD_Z = scales[[s]] / sd_pop,
             row.names = NULL)
}))
print(error_scales, row.names = FALSE)

# 4. Conditional Monte Carlo rank sensitivity ------------------------------
# Two O3 z-scores receive independent N(0, sigma_z^2) perturbations per district.
# Common standard-normal draws across the two scenarios enable comparison.
# Use fixed original z calibration: no re-standardization of perturbed columns,
# no clipping (a standardized stress test, not a physical concentration model),
# and no change to PM2.5, Heat, Coastal, Drought, Exposure, Vulnerability or weights.
# Same number of draws as Code 67 indicator uncertainty assessment.
seed <- 67031L; draws <- 2000L
set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
noise <- array(rnorm(n * 2L * draws), dim = c(n, 2L, draws))
rank_desc <- function(x) rank(-x, ties.method = "average")
rank0 <- list(Multi_Hazard = rank_desc(H0), Composite_CRI = rank_desc(CRI0))
qval <- function(x, p) unname(quantile(x, p, type = 7))
run_scenario <- function(s) {
  sig <- scales[[s]] / sd_pop
  rho <- matrix(NA_real_, draws, 2L, dimnames = list(NULL, names(rank0)))
  shifts <- rho
  ranks <- setNames(lapply(names(rank0), function(x) matrix(NA_real_, n, draws)), names(rank0))
  for (i in seq_len(draws)) {
    A <- AP0
    A[, 3:4] <- AP0[, 3:4, drop = FALSE] + sweep(noise[, , i], 2, sig, "*")
    v <- reconstruct(A)
    rr <- list(Multi_Hazard = rank_desc(v$H), Composite_CRI = rank_desc(v$CRI))
    for (j in names(rank0)) {
      ranks[[j]][, i] <- rr[[j]]
      rho[i, j] <- cor(rank0[[j]], rr[[j]], method = "pearson") # Spearman = Pearson of midranks
      shifts[i, j] <- mean(abs(rank0[[j]] - rr[[j]]))
    }
  }
  stopifnot(all(is.finite(rho)), all(is.finite(shifts)))
  summary <- do.call(rbind, lapply(names(rank0), function(j) {
    data.frame(Scenario = s, Index = j, N_Districts = n, Draws = draws,
               Median_Spearman = median(rho[, j]), Spearman_Lower = qval(rho[, j], .025),
               Spearman_Upper = qval(rho[, j], .975),
               Median_Mean_Abs_Rank_Shift = median(shifts[, j]), row.names = NULL)
  }))
  by_draw <- data.frame(Scenario = s, Draw = seq_len(draws),
                        Spearman_Multi_Hazard = rho[, "Multi_Hazard"],
                        Spearman_Composite_CRI = rho[, "Composite_CRI"],
                        Mean_Abs_Rank_Shift_Multi_Hazard = shifts[, "Multi_Hazard"],
                        Mean_Abs_Rank_Shift_Composite_CRI = shifts[, "Composite_CRI"])
  by_district <- do.call(rbind, lapply(names(rank0), function(j) {
    m <- ranks[[j]]
    cbind(O[ids], Scenario = s, Index = j, Baseline_Rank = rank0[[j]],
          Rank_Lower = apply(m, 1, qval, p = .025), Rank_Median = apply(m, 1, median),
          Rank_Upper = apply(m, 1, qval, p = .975),
          Mean_Abs_Rank_Shift = rowMeans(abs(sweep(m, 1, rank0[[j]], "-"))),
          row.names = NULL)
  }))
  message("Completed: ", s, " (", draws, " draws)")
  list(summary = summary, by_draw = by_draw, by_district = by_district)
}
results <- lapply(names(scales), run_scenario)
collect <- function(x) do.call(rbind, lapply(results, `[[`, x))
summary <- collect("summary"); by_draw <- collect("by_draw"); by_district <- collect("by_district")
stopifnot(nrow(summary) == 4L, nrow(by_draw) == 2L * draws, nrow(by_district) == 4L * n)

notes <- data.frame(
  Item = c("Purpose", "Primary specification", "Code 66 input", "Code 06 input",
           "Code 66 MD5", "Code 06 MD5", "Baseline QA", "Perturbed indicators", "Fixed inputs",
           "Four-year scenario", "Annual scenario", "Conversion", "Perturbation model",
           "Physical bounds", "Scaling", "Rank statistics", "Seed and draws", "Interpretation"),
  Description = c("Ozone-specific rank sensitivity; complements Table S13",
    "Administrative-area (Original); 158 districts; full 22-indicator baseline from Code 66",
    basename(file66), basename(file06), unname(tools::md5sum(file66)), unname(tools::md5sum(file06)),
    "Zero-noise reconstruction must match Code 66 to 1e-10 before simulation",
    "HAP3 summer O3 MDA8 mean and HAP4 summer O3 exceedance frequency only",
    "PM2.5, Heat, Coastal, Drought, E, V and original hazard weights fixed; no PCA or IDW rerun",
    "RMSE across 44 matched four-year station means; primary temporally matched stress-test proxy",
    "Pooled annual station-year LOOCV RMSE; secondary, larger error-scale stress test",
    "sigma_z = RMSE / (sample district SD * sqrt((n-1)/n)); fixed baseline z-score calibration",
    "Independent zero-mean Gaussian errors across districts and O3 indicators; common random draws across scenarios; no bias/covariance model",
    "Unbounded standardized perturbations, not plausible physical forecasts; no clipping or re-standardization",
    "Recompute air-pollution family min-max; combine with fixed other families; no extra H min-max; multiply by E and V; final CRI min-max",
    "Spearman correlations using average ranks; rank 1 is highest; report median and empirical 2.5th/97.5th percentiles",
    paste(seed, "Mersenne-Twister/Inversion;", draws, "draws per scenario"),
    "Conditional simulation sensitivity only; station-level RMSE is a proxy, not measured district-level uncertainty, a confidence interval, or external validation"),
  stringsAsFactors = FALSE
)
tables <- list(README = notes, Baseline_QA = qa, Error_Scales = error_scales,
               Summary = summary, Simulation_Draws = by_draw, District_Rank_Sensitivity = by_district)
export(tables, 7)
print(summary, digits = 6, row.names = FALSE)
cat("Baseline QA: PASS\n")
