# Investigating the Relationship Between Kidney Function and Bone Health

A cross-sectional analysis of **estimated glomerular filtration rate (eGFR)** and **femoral neck bone mineral density (BMD)** in U.S. adults aged 50 and older using pooled **NHANES** data from 2005–2020 (`n = 11,580`).

## Research Question

In U.S. adults aged 50+, what is the association between kidney function—measured by **eGFR** (mL/min/1.73 m², CKD-EPI 2021 race-free equation)—and **femoral neck BMD** (`DXXNKBMD`, g/cm²) after adjusting for age, sex, BMI, race/ethnicity, and survey cycle using NHANES examination weights, and how does the effect of a **10 mL/min/1.73 m² decrease in eGFR** compare to **10 years of aging**?

*(Total femur BMD, `DXXOFBMD`, is included as a secondary sensitivity check.)*

## Key Findings

* **Simpson's Paradox / Age Confounding (H1 confirmed):** The crude linear association between eGFR and femoral neck BMD is strongly positive (`+0.0062 g/cm²` per `+10 eGFR`, 95% CI: `[0.0046, 0.0077]`, `p < 0.0001`). After adjusting for age and sex, the slope flips negative (`−0.0057`), attenuates with BMI (`−0.0031`), and collapses to **essentially zero** after adjusting for race/ethnicity and survey weights (`−0.0002 g/cm²`, 95% CI: `[−0.0019, +0.0015]`, `p = 0.8328`)—roughly 172× smaller than 10 years of aging (`−0.0345 g/cm²`).
* **Race/Ethnicity Confounding (`RIDRETH1`):** Although the CKD-EPI 2021 equation is race-free, Non-Hispanic Black participants had both the lowest mean eGFR (`75.3 mL/min/1.73 m²`) and the highest mean femoral neck BMD (`0.845 g/cm²`) despite being younger on average than Non-Hispanic White participants (`63.1` vs. `66.9` years). Omitting `RIDRETH1` therefore induced an artificial negative slope.
* **Non-Linear Threshold Effect at eGFR 60–65 (H2 confirmed):** A piecewise linear model dramatically outperforms a single straight line (`ΔAIC = 48.6`, optimal knot at `eGFR = 65` mL/min/1.73 m²). Fixing the knot at the clinical CKD Stage 3 threshold (`eGFR = 60`) reveals two opposing slopes that cancel out in the linear model:
  * **Below eGFR 60:** **`+0.0132 g/cm²` per `+10 eGFR`** (95% CI: `[+0.0096, +0.0169]`, `p < 0.0001`) — losing 10 eGFR units is associated with **38% of the BMD loss of 10 years of aging**, consistent with CKD–Mineral and Bone Disorder (CKD-MBD).
  * **Above eGFR 60:** **`−0.0034 g/cm²` per `+10 eGFR`** (95% CI: `[−0.0052, −0.0015]`, `p = 0.0003`) — a mild inverse effect consistent with **muscle-mass confounding** in creatinine-based eGFR.
* **Data Quality & Selection Bias:** Femoral BMD missingness ranges from `16.7%` to `23.8%` across cycles and is non-random—excluded participants are older (`67.3` vs. `64.8` yrs), heavier (`BMI 33.2` vs. `28.6`), more often female (`60.7%` vs. `47.9%`), and more likely to have `eGFR < 60` (`21.0%` vs. `13.6%`).

## Data Sources

This project uses publicly available **National Health and Nutrition Examination Survey (NHANES)** data published by the CDC/NCHS across five cycles (`2005–06`, `2007–08`, `2009–10`, `2013–14`, and `2017–20` pre-pandemic).

* **NHANES Data Portal:** [https://wwwn.cdc.gov/nchs/nhanes/default.aspx](https://wwwn.cdc.gov/nchs/nhanes/default.aspx)
* **Cycle Pages:**
  * [2005–2006](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2005)
  * [2007–2008](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2007)
  * [2009–2010](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2009)
  * [2013–2014](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2013)
  * [2017–2020 (Pre-Pandemic)](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?Cycle=2017-2020)

*(Cycles `2011–12` and `2015–16` are excluded because femoral DXA scans were not collected in those cycles.)*

## Obtaining & Preparing the Data

For each of the five cycles above, download the following four XPT (SAS Transport) files from the CDC NHANES portal:
1. **Demographics:** `DEMO_D` / `DEMO_E` / `DEMO_F` / `DEMO_H` / `P_DEMO` (`SEQN`, `RIDAGEYR`, `RIAGENDR`, `RIDRETH1`, `SDMVPSU`, `SDMVSTRA`, `WTMEC2YR` / `WTMECPRP`)
2. **Body Measures:** `BMX_D` / `BMX_E` / `BMX_F` / `BMX_H` / `P_BMX` (`BMXBMI`)
3. **Standard Biochemistry Profile:** `BIOPRO_D` / `BIOPRO_E` / `BIOPRO_F` / `BIOPRO_H` / `P_BIOPRO` (`LBXSCR` — serum creatinine)
4. **Dual-Energy X-ray Absorptiometry – Femur:** `DXXFEM_D` / `DXXFEM_E` / `DXXFEM_F` / `DXXFEM_H` / `P_DXXFEM` (`DXXNKBMD`, `DXXOFBMD`)

Place the downloaded `.xpt` files in the data directory expected by `ckd-bone-health/paul_bone.ipynb`. The notebook merges all cycles on `SEQN`, computes combined examination weights (`wt_combined`), derives race-free **CKD-EPI 2021 eGFR**, filters to adults aged `50+`, and performs complete-case filtering (`n = 11,580`).

## Installation & Running the Project (using `uv`)

1. **Install `uv`** (if not already installed):
   ```bash
   # Windows (PowerShell)
   powershell -ExecutionPolicy ByPass -c "irm [https://astral.sh/uv/install.ps1](https://astral.sh/uv/install.ps1) |
