# Data Dictionary: Java Island Daily Climate Dataset (1964–2014)

## 1. Dataset Overview

* **Cleaned File:** `data/indonesia_java_climate_1964_2014.csv`
* **Cleaning Script:** `scripts/clean_data_java.R`
* **Study Area:** Java Island, Indonesia
  * **Query Bounding Box:** `106.00°E, 8.80°S, 114.30°E, 6.00°S` (`106, -8.8, 114.3, -6`)
  * **Effective Land Grid Box:** `106.125°E, 8.625°S, 114.125°E, 6.125°S` (ocean grids are excluded automatically by GLDAS)
* **Date Range:** `1964-01-01` to `2014-12-30` (51 years, daily continuous)
* **Sample Size:** `n = 18,627` daily observations (0 missing calendar days, 0 `NA` values, 0 non-positive values)
* **Data Source:** NASA Global Land Data Assimilation System (GLDAS) Catchment Land Surface Model L4 Daily 0.25° × 0.25° V2.0 (`GLDAS_CLSM025_D v2.0`), downloaded from NASA Giovanni (`Time Series, Area-Averaged`).

---

## 2. Variable Definitions

| Column Name | Data Type | Units | Raw NASA Variable & Conversion | Description | Observed Range (Mean ± SD) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `date` | Date (`YYYY-MM-DD`) | — | `time` (converted to Date) | Calendar date of each daily observation (`1964-01-01` to `2014-12-30`). | 18,627 consecutive days |
| `year` | Integer | Year | Extracted from `date` | Calendar year (used to extract annual maxima/minima). | `1964` – `2014` |
| `month` | Integer | Month | Extracted from `date` | Calendar month (`1` = Jan to `12` = Dec). | `1` – `12` |
| `season` | String (Categorical) | — | Grouped from `month` | Monsoon season in Java Island (see Section 3). | 3 categories |
| `sw_rad_wm2` | Numeric | W/m² | `SWdown_f_tavg` (no change) | Area-averaged daily downward shortwave solar radiation at the surface. | `105.13` – `348.50` (`207.71 ± 27.70`) |
| `evap_mm_day` | Numeric | mm/day | `Evap_tavg` × `86400` (`kg m⁻² s⁻¹` to `mm/day`) | Area-averaged daily total land-surface evapotranspiration. | `1.88` – `12.05` (`4.56 ± 1.19`) |
| `qair_g_kg` | Numeric | g/kg | `Qair_f_tavg` × `1000` (`kg kg⁻¹` to `g/kg`) | Area-averaged daily near-surface atmospheric specific humidity. | `14.19` – `20.79` (`17.14 ± 0.72`) |

---

## 3. Monsoon Season Classification (`season`)

Because Java Island is in the Southern Hemisphere and has clear wet and dry monsoon seasons, the daily data are split into three seasonal groups. This helps account for seasonality and temporal dependence when fitting MLE models:

| Season Label | Months Included | Days (`n`) | Typical Weather Pattern |
| :--- | :--- | :---: | :--- |
| `Wet Season (NW Monsoon)` | Nov, Dec, Jan, Feb, Mar | 7,713 | More cloud cover, lower solar radiation, higher moisture, and higher evapotranspiration. |
| `Dry Season (SE Monsoon)` | May, Jun, Jul, Aug, Sep | 7,803 | Clearer skies, higher solar radiation, drier land surface, and lower evapotranspiration. |
| `Transition` | Apr, Oct | 3,111 | Transition months between the wet and dry seasons. |

---

## 4. Data Cleaning & Quality Checks

1. **Raw Source Files (stored in `data/raw/`):**
   * `g4.areaAvgTimeSeries.GLDAS_CLSM025_D_2_0_SWdown_f_tavg.19640101-20141230.106E_8S_114E_6S.csv`
   * `g4.areaAvgTimeSeries.GLDAS_CLSM025_D_2_0_Evap_tavg.19640101-20141230.106E_8S_114E_6S.csv`
   * `g4.areaAvgTimeSeries.GLDAS_CLSM025_D_2_0_Qair_f_tavg.19640101-20141230.106E_8S_114E_6S.csv`
2. **Header & Missing Value Handling:** The Giovanni metadata header is skipped automatically in R by locating the first `YYYY-MM-DD` date row. NASA fill values (`-9999`) are replaced with `NA` (no fill values were found across the three variables).
3. **Unit Scaling for MLE:** Multiplying evapotranspiration by `86400` and specific humidity by `1000` scales the raw values (originally around `10⁻⁵` and `10⁻²`) to a normal numeric range (`10⁰–10¹`). This helps avoid unstable Hessian and Fisher Information matrices when running `optim()` in R.

---

## 5. Data Citations

* Li, B., Beaudoing, H., Rodell, M., & NASA/GSFC/HSL. (2018). *GLDAS Catchment Land Surface Model L4 daily 0.25 x 0.25 degree V2.0* (`GLDAS_CLSM025_D`) [Data set]. Goddard Earth Sciences Data and Information Services Center (GES DISC). https://doi.org/10.5067/LYHA9088MFWQ
* Acker, J. G., & Leptoukh, G. (2007). Online analysis enhances use of NASA Earth science data. *Eos, Transactions American Geophysical Union*, 88(2), 14–17. https://doi.org/10.1029/2007EO020003
* Rodell, M., et al. (2004). The Global Land Data Assimilation System. *Bulletin of the American Meteorological Society*, 85(3), 381–394. https://doi.org/10.1175/BAMS-85-3-381
