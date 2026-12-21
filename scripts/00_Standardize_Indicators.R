# Standardize the 18 publicly distributed district-level indicators.
source(file.path(Sys.getenv("CRI_ROOT", unset = "."), "scripts", "common.R"))
raw <- read_csv(file.path(data_dir, "District_Indicators_Raw.csv"))
validate_districts(raw)
reference <- align_districts(raw, read_csv(file.path(data_dir, "District_Indicators_Zscore.csv")))
raw_cols <- c("LST_JJA_2022_2024_C", "Air_Temp_JJA_2022_C", "Storm_Surge_2024_m", "SSH_2019_2024_m", "Drought_Index_1960_2024", "PM25_AnnualMean_2022_2025_ug_m3", "PM25_Exceedance_2022_2025_pct", "O3_JJA_MDA8_Mean_2022_2025_ppb", "O3_JJA_Exceedance_2022_2025_pct", "Population_Density_2023_per_km2", "Housing_Unit_Density_2023Q4_per_km2", "Age65plus_2023_pct", "Under5_2023_pct", "Female_2023_pct", "Poverty_2023_pct", "Age65plus_Living_Alone_2023_pct", "Disability_2023_pct", "Low_Educational_Attainment_2023_pct")
z_cols <- c("LST_JJA_2022_2024_C_z", "Air_Temp_JJA_2022_C_z", "Storm_Surge_2024_m_z", "SSH_2019_2024_m_z", "Drought_Index_1960_2024_z", "PM25_AnnualMean_2022_2025_ug_m3_z", "PM25_Exceedance_2022_2025_pct_z", "O3_JJA_MDA8_Mean_2022_2025_ppb_z", "O3_JJA_Exceedance_2022_2025_pct_z", "Population_Density_2023_per_km2_z", "Housing_Unit_Density_2023Q4_per_km2_z", "Age65plus_2023_pct_z", "Under5_2023_pct_z", "Female_2023_pct_z", "Poverty_2023_pct_z", "Age65plus_Living_Alone_2023_pct_z", "Disability_2023_pct_z", "Low_Educational_Attainment_2023_pct_inverted_z")
numcheck(raw, raw_cols)
numcheck(reference, z_cols)
standardized <- raw[public_ids]
for (i in seq_along(raw_cols)) {
  x <- raw[[raw_cols[i]]]
  if (raw_cols[i] == "Low_Educational_Attainment_2023_pct") x <- max(x) + min(x) - x
  standardized[[z_cols[i]]] <- z(x)
  check_close(standardized[[z_cols[i]]], reference[[z_cols[i]]], z_cols[i])
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(standardized, file.path(output_dir, "00.Standardized_Indicators.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
message("All 18 indicators agree with the supplied standardized matrix.")
