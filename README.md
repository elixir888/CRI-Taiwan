# Urban climate risk across Taiwan’s six special municipalities

Data and R scripts for a 22-indicator Climate Risk Index (CRI) covering 158 districts in six municipalities. The primary analysis uses administrative areas; the sensitivity analysis uses built-up areas. The CRI is a relative screening index, not a validated predictor of observed impacts.

## Data

| File in `data/` | Content |
|---|---|
| `District_Indicators_Raw.csv` | 18 public indicators before standardization (Raw) |
| `District_Indicators_Zscore.csv` | Corresponding standardized indicators (Z-score) |
| `Supporting_Data.csv` | Population, housing, area, built-up indicators, LST coverage and valid-observation counts (Supporting) |
| `Air_Pollution_LOOCV_Input.csv` | Annual station-level indicators and coordinates, 2022–2025 (LOOCV) |
| `District_Boundaries_6_Municipalities.zip` | District geometries and identifiers (Boundaries) |

`Data_Dictionary.csv` defines the fields using the short dataset labels above. Join district CSVs by `TOWNCODE` (text); join station records by `Year` and `Station_ID`. Z-score fields append `_z` to the corresponding raw name and are dimensionless. Low educational attainment instead appends `_inverted_z` (inverted before standardization). All z-scores use population SD across 158 districts. JJA = June–August; MDA8 = maximum daily 8-hour average.

## Data availability

Four indicators are not distributed: coastal erosion (redistribution requires provider permission), heart disease, diabetes and health care facility density (HWDC access conditions). Full CRI reproduction requires authorized access to these four indicators. Public data alone support standardization, station-level interpolation cross-validation (Table S13), and the district-level LST observation diagnostics (Table S5(c)).

Sources and periods are listed in the data dictionary. Housing uses public MOI tax-registered residential unit statistics for 2023 Q4 (112Q4). Administrative district boundaries were derived from the [NLSC/MOI township boundary dataset (7441)](https://data.gov.tw/en/datasets/7441), March 2023 vintage (original filename `TOWN_MOI_1120317.shp`; official metadata revision 13 March 2023). The authors spatially processed the boundaries for the 158 districts. The archived study geometries are distributed under Taiwan's Open Government Data License v1.0; see `Boundary_Source.txt` and the original metadata XML inside the boundary ZIP. USGS Landsat data are public domain; ESA WorldCover 2021 v200 (Zanaga et al., 2022) is CC BY 4.0. Other data retain their respective source terms. Cite the study and acknowledge the original providers.

## Reproduction

Place the public inputs in `data/` and the R files in `scripts/`. Run from the repository root using R with `readxl`, `openxlsx`, `sf` and `spdep` installed.

```sh
Rscript scripts/00_Standardize_Indicators.R
Rscript scripts/06_Air_Pollution_LOOCV.R
```

Code 06 reports within-year predictive R², RMSE, MAE, district SD, RMSE/SD and matched four-year station-mean diagnostics. After supplying the four authorized standardized indicators as described in `README_Run.txt`, run scripts 66, 67, 68 and 69 in that order. Then run `Rscript scripts/07_Ozone_Sensitivity.R` (requires results of Codes 06 and 66 and the authorized inputs) to reproduce the O₃-specific conditional rank sensitivity in Table S7(b). This uses fixed weights and 2,000 Gaussian perturbations per scenario (seed 67031); station-level RMSE is an error-scale proxy, not measured district-level uncertainty or validation. Outputs are saved in `results/`. Keep authorized inputs and full-model outputs outside public version control. See `README_Run.txt` for input requirements and execution details.
