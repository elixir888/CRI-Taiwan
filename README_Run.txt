CRI analysis: execution instructions

Place the scripts/ directory and .gitignore in the repository root. Place the following published inputs in data/:
  District_Indicators_Raw.csv
  District_Indicators_Zscore.csv
  Supporting_Data.csv
  Air_Pollution_LOOCV_Input.csv
  District_Boundaries_6_Municipalities.zip

R 4.4.0 was used in the study. The spatial packages were sf 1.0-21 and spdep 1.4-1. Install readxl, openxlsx, sf and spdep before running the scripts. Run from the repository root. Each analysis writes one result file; no figures or duplicate CSV exports are generated.

Public analyses (no restricted inputs required):
  Rscript scripts/00_Standardize_Indicators.R
  Rscript scripts/06_Air_Pollution_LOOCV.R

Full 22-indicator analyses:
The public district matrix contains 18 indicators. Four indicators are not distributed: coastal erosion (redistribution permission not confirmed), heart disease, diabetes, and health care facility density (HWDC access/authorization conditions). These must be obtained through the relevant providers and processed according to the study methods. Supply the actual standardized values, not zeros, synthetic substitutes, or a reduced 18-indicator index. The separately authorized CSV must contain one row per district (158 total) and the exact headers:
  TOWNCODE,Coastal_Erosion_z,Heart_Disease_z,Diabetes_z,Health_Care_Facility_Density_z
All four standardized values must use population SD across the same 158 districts and the original indicator direction. Keep this file outside the public repository. Set the environment variable CRI_RESTRICTED_INPUT to its path before running the full analyses. In R, for example, Sys.setenv(CRI_RESTRICTED_INPUT = file.choose()) and source the scripts below in order; from a terminal, set the environment variable in the shell first.
  Rscript scripts/66_CRI_Construction.R
  Rscript scripts/67_Aggregation_Robustness.R
  Rscript scripts/68_Inequality.R
  Rscript scripts/69_Spatial_Association.R

Results: results/00.Standardized_Indicators.csv and five analysis workbooks (06, 66, 67, 68, 69). The output directory can be set with CRI_OUTPUT_DIR. All full-model outputs must remain local unless authorized for redistribution; composite or component scores may disclose excluded indicators. Do not commit results/ or authorized input files. The public data do not alone reproduce the full 22-indicator CRI.

The public boundary archive contains the six original municipality geometries with identifiers only. Code 69 uses the archived geometries, EPSG:3826, first-order Queen contiguity (1 m snapping tolerance), and the outer-perimeter proxy specified in the manuscript. No newer boundary dataset is required.
