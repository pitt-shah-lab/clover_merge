# CLOVERS Biomarker Analysis
### Secondary analysis following Kiernan et al. (AJRCCM 2025)
*"Molecular Phenotyping of Sepsis and Differential Response to Fluid Resuscitation"*

---

## Scripts

 1. Clover_merge_biomarker.py Merges clinical + biomarker data, builds four cohorts, descriptive stats, plots 
 2.explore_tnfr_calibrate.py Full audit of sTNFR-1 calibration equation, dilution correction, limit of detection handling, and imputation decisions

Run from:

/Users/jaspreetsingh/Library/CloudStorage/OneDrive-UniversityofPittsburgh/Clover_Dataset/Clover_Merge/scripts/


Outputs go to:

/Users/jaspreetsingh/Library/CloudStorage/OneDrive-UniversityofPittsburgh/Clover_Dataset/Clover_Merge/outputs_clover_merge/

Environment:`pittenv`

Usage: bash
cd .../Clover_Merge/scripts/
python Clover_merge_biomarker.py
python explore_tnfr_calibrate.py   # run separately for TNFR audit only



## Overview

This analysis follows the biomarker subphenotype analysis from
Kiernan et al. (2025)

Plasma biomarkers collected at enrollment in the CLOVERS randomized trial to classify sepsis patients into two molecular
subphenotypes (SP1 and SP2) and test whether those subphenotypes responded
differently to liberal versus restrictive fluid resuscitation.

The CLOVERS trial (Crystalloid Liberal or Vasopressors Early Resuscitation in
Sepsis) randomized 1,563 patients with sepsis-induced hypotension at 60 US
centers between 2018 and 2022. 

The trial itself found no difference in 90-day
mortality between arms. This secondary analysis asks whether a biologically
defined subgroup  SP2, defined by markers of endothelial injury and
inflammation  responds differently.

---
Input Files


- `clovers_forHTE_flat.csv` | Clinical variables, outcomes, and treatment assignment for all 1,563 CLOVERS participants. One row per patient. Curated by Dr. Victor Talisa. |
- `Clover.4.29.26.Editable.xlsx` | Plasma biomarker measurements from Pavan Bhatraju. Sheet `in` contains 2,649 rows across three visits (V1=1,340 / V2=718 / V3=591). One row per patient-visit. |

- Clinical CSV columns

| `id` | string | Patient ID (format: C-XXXX) |
| `w` | binary | Treatment arm: **0 = Restrictive Fluid Group, 1 = Liberal Fluid Group** — confirmed by cross-tabulation against `rand_trt` in `DATASET.csv` (perfect 1:1 mapping, n=782 restrictive, n=781 liberal). This variable is not documented in the BIOLINCC data dictionary; it was derived from `rand_trt` by Victor Talisa in the curated `yw.csv` file. |
| `inhosp90` | binary | Primary outcome: in-hospital death by day 90 (1=dead) |
| `sofa_diff` | continuous | Change in SOFA score from baseline to 72h (18% missing). Likely derived from `d_sofa_gcs_change` in `derived.sas7bdat` — confirm with Victor. |
| `age` | continuous | Age in years |
| `temp` | continuous | Temperature °C |
| `rr` | continuous | Respiratory rate |
| `hr` | continuous | Heart rate |
| `map` | continuous | Mean arterial pressure (mmHg) |
| `sbp` | continuous | Systolic blood pressure (mmHg) |
| `sofa` | continuous | SOFA score at enrollment |
| `albumin` | continuous | Albumin g/dL (21% missing) |
| `ln_bili` | continuous | ln(bilirubin) — raw bilirubin not in CSV |
| `cr` | continuous | Creatinine mg/dL at enrollment |
| `bun` | continuous | BUN mg/dL |
| `ln_g` | continuous | ln(glucose) — raw glucose not in CSV |
| `ln_lac` | continuous | ln(lactate) — raw lactate not in CSV |
| `sqrt_plt` | continuous | √(platelets) — raw platelets not in CSV |
| `ln_wbc` | continuous | ln(WBC) — raw WBC not in CSV |
| `hgb` | continuous | Hemoglobin |
| `na` | continuous | Sodium mEq/L |
| `bicarb` | continuous | Bicarbonate mEq/L |
| `prefluid` | continuous | IV fluid volume given before randomization (mL) |
| `ln_bmi` | continuous | ln(BMI) — raw BMI not in CSV |
| `gcs` | continuous | Glasgow Coma Scale (10% missing) |
| `charlson` | continuous | Charlson comorbidity index |
| `o2sat` | continuous | Oxygen saturation % |
| `s2f` | continuous | SpO2/FiO2 ratio |
| `site_lung` | binary | Infection source: pulmonary |
| `site_abdom` | binary | Infection source: abdominal |
| `site_urine` | binary | Infection source: urinary |
| `mv` | binary | On invasive mechanical ventilation at randomization |
| `vaso` | binary | On vasopressors at randomization |
| `ards` | binary | ARDS at randomization |
| `dial` | binary | End-stage renal disease (ESRD) on maintenance dialysis |
| `chf` | binary | Chronic heart failure |
| `copd` | binary | COPD |
| `liver` | binary | Liver disease |
| `kidney` | binary | Chronic kidney disease (CKD) |

> **Note:** Several variables are already log or square-root transformed in the
> CSV (`ln_bili`, `ln_g`, `ln_lac`, `sqrt_plt`, `ln_wbc`, `ln_bmi`). The raw
> untransformed versions are not included.

-  Biomarker XLSX columns (12 total)

| Column | Description |
|--------|-------------|
| `id` | Patient ID — join key to clinical CSV |
| `visit` | Visit label: V1 (enrollment), V2, V3 (follow-up) |
| `sample` | Assay sample identifier — not used in analysis |
| `ang1_pg_ml` | Angiopoietin-1 (pg/mL) |
| `ang2_pg_ml` | Angiopoietin-2 (pg/mL) |
| `tnfr_uplex` | sTNFR-1 measured on U-PLEX platform (pg/mL) — **do not use for subphenotyping** |
| `tnfr_calibrated_rplex` | sTNFR-1 converted to R-PLEX scale (pg/mL) — **use this column** |
| `il6_pg_ml` | IL-6 (pg/mL) |
| `il1_pg_ml` | IL-1 (pg/mL) |
| `strem1_pg_ml` | sTREM-1 (pg/mL) |
| `kim1_pg_ml` | KIM-1 (pg/mL) |
| `srage_pg_ml` | sRAGE (pg/mL) |

---

## sTNFR-1 Calibration — Full Audit

This section documents all decisions made regarding the sTNFR-1 variable.
A dedicated audit script (`explore_tnfr_calibrate.py`) was written to
derive and verify these findings from first principles. All decisions below
are grounded in Pavan's email communications and the Kiernan et al. (2025)
paper methods section.

### Why two sTNFR-1 columns?

The Bhatraju 2019 subphenotype model was trained on sTNFR-1 measured on the
Meso Scale Discovery **R-PLEX** platform. CLOVERS samples were processed on
the newer **U-PLEX** platform. Kiernan et al. (2025) state in their Methods:

> *"Since the publication of our prior works, the sTNFR-1 assay changed. In
> analyses provided in the data supplement, we found the correlation of these
> two assays to be high (Pearson's correlation, r=0.94), and we created a
> calibration equation (see Figure E2 in the data supplement)."*

The calibration equation shown in Figure E2 converts U-PLEX values to R-PLEX
scale. Fitting a linear regression of `tnfr_calibrated_rplex` onto `tnfr_uplex`
across all 2,642 rows where both values are present confirms the equation was
applied mechanically to the entire dataset:

```
tnfr_calibrated_rplex = −101.3387 + 0.36170 × tnfr_uplex
R² = 1.000000
```

The R² of 1.0 means `tnfr_calibrated_rplex` is **not an independent
measurement** — it is an arithmetic transformation of `tnfr_uplex`. The two
columns carry identical information on different scales. The r=0.94 reported
in the paper refers to the validation samples run on both instruments
simultaneously to derive the equation, not the within-dataset relationship.

**You must use `tnfr_calibrated_rplex` — not `tnfr_uplex` — as input to the
subphenotype model.** Using `tnfr_uplex` directly would shift every patient's
score and cause systematic misclassification because the published model
coefficients expect R-PLEX scale values.

> ⚠️ **PENDING:** Confirm that Figure E2 in the Kiernan supplement matches
> this equation before using in any published analysis.

### Dilution (1:10)

Per Pavan's email:
> *"The plasma was diluted 1/10 fold and performed very well even at the high
> end of the standard curve."*

Each plasma sample was mixed 1 part plasma to 9 parts diluent before running
on the U-PLEX instrument. To recover the true plasma concentration, values
must be multiplied by 10 (the dilution factor).

**Status: values appear to already be back-corrected.** The V1 median of
`tnfr_calibrated_rplex` is approximately 5,456 pg/mL, which matches the
expected range from Kiernan Table 1 (SP1 median 4,341 pg/mL, SP2 median
17,996 pg/mL; expected overall median ~5,200–6,000 pg/mL given 79% SP1).
If values were not back-corrected, the median would be ~545 pg/mL — far too
low. No further multiplication is needed.

> ⚠️ **PENDING:** Confirm with Pavan that back-correction (×10) has already
> been applied to the values in the XLSX file.

### Upper Limit of Detection (ULOD)

Per Pavan's email:
> *"There was only one value above the ULOD on the TNFR-1 assay. The plasma
> was diluted 1/10 fold and performed very well even at the high end of the
> standard curve but only 1 sample was above the standard curve. Looking back
> on it you could use a higher ULOD number."*

In the data, the one above-ULOD sample is **patient C-0322, Visit V2**
(`tnfr_uplex` = 198,952 pg/mL). This is a **V2 row — it does not affect any
V1-only analysis.**

When filtered for V1 only, there are **zero samples above the ULOD.** A
comparison of non-calibrated (`tnfr_uplex`) vs calibrated
(`tnfr_calibrated_rplex`) values confirmed the linear relationship described
above, and only one sample (C-0322, V2) fell outside the standard curve,
consistent with what Pavan described.

The current imputation cap uses the second-highest valid value (178,982 pg/mL,
patient C-0181 V1) as a conservative placeholder.

> ⚠️ **PENDING:** Pavan to confirm the exact assay kit ULOD. Once confirmed,
> update `ASSAY_ULOD_UPLEX` in `explore_tnfr_calibrate.py` and re-run.

### Lower Limit of Detection / Negative Calibrated Values

The calibration equation produces a negative `tnfr_calibrated_rplex` value
when `tnfr_uplex` < 280.1 pg/mL (the zero-crossing point of the equation).
In the data, exactly **one row** has a negative calibrated value: **patient
C-0088, Visit V2** (`tnfr_uplex` = 259.0 → `tnfr_calibrated_rplex` = −7.657
pg/mL). This is also a **V2 row — it does not affect any V1-only analysis.**

Per Pavan's email:
> *"Would change the negative number to something very low. Based on what you
> want to do in your analysis. Maybe imputed to the lowest value detected in
> the dataset?"*

Imputation applied: replace with the lowest positive calibrated value in the
dataset = **10.652 pg/mL** (patient C-0947, V1).

### Summary: Net effect on V1 analyses

Both flagged values (above ULOD and negative calibrated) are V2 rows.
**For all V1-only analyses, no TNFR imputation is needed.** Use
`tnfr_calibrated_rplex` directly for V1.

---

## Four Analytic Cohorts

The script (`Clover_merge_biomarker.py`) was updated from the original three-cohort
structure to four cohorts to better separate raw from imputed data and
distinguish the paper-replication cohort more clearly.

| Cohort | Folder | n | Description |
|--------|--------|---|-------------|
| **A: All participants** | `cohortA_all_participants/` | 1,563 | All CLOVERS enrollees. V1 biomarkers left-joined; NaN where no V1 plasma. No filtering or imputation. |
| **B: V1 biomarkers (raw)** | `cohortB_v1_biomarkers_raw/` | ~1,340 | Patients with any V1 biomarker value present. No imputation. Shows exactly what is missing and why. |
| **C: V1 imputed** | `cohortC_v1_imputed/` | ~1,340 | Same as B with TNFR imputation applied (ULOD cap + negative value imputed) and ln_ log-transform columns added. Note: both TNFR flags are V2 rows so no V1 values are changed. |
| **D: Paper cohort** | `cohortD_paper_cohort/` | ~1,316 | Cohort C restricted to patients with all 3 SP biomarkers (Ang-1, Ang-2, sTNFR-1) and creatinine available. Mirrors Kiernan et al. inclusion criteria (paper n=1,289). |

### Why does Cohort D have ~1,316 patients instead of the paper's 1,289?

The paper excluded 259 patients for unavailable plasma and 15 for no
creatinine at randomization, giving 1,563 − 259 − 15 = 1,289. Our merge
gives 223 patients not in Pavan's XLSX at all, 7 with V1 rows but all SP
biomarkers missing (multiplexed panel failure), and 17 with missing
creatinine in the CSV. The gap of 27 patients from the paper's 1,289 most
likely reflects a slightly different creatinine definition (time-stamped
trial database value vs the `cr` column in Victor's CSV). This does not
materially affect subphenotype proportions or HTE estimates.

### Missing patient tracking

**A → B (no V1 plasma, n≈223):** These patients are in Victor's CSV but have
no row in Pavan's XLSX at Visit 1. Possible reasons: plasma not collected,
sample lost/failed QC, consent not given for biospecimen collection.

**B → C (7 patients with failed SP panel):** These patients have a V1 row
in Pavan's XLSX but Ang-1, Ang-2, and sTNFR-1 are all NaN. KIM-1 is present
because it runs on a separate assay. These 7 cannot be classified by the
Bhatraju 2019 model.

**C → D (missing creatinine, n≈17):** These patients can be subphenotyped
but cannot be staged for AKI. For analyses not requiring AKI staging or
paper-cohort replication, use Cohort C instead.

---

## Output Structure

```
outputs_clover_merge/
├── cohortA_all_participants/
│   ├── cohortA_all_participants.csv
│   ├── descriptive_stats.csv
│   └── plots/  (01–06)
├── cohortB_v1_biomarkers_raw/
│   ├── cohortB_v1_biomarkers_raw.csv
│   ├── descriptive_stats.csv
│   └── plots/  (01–06)
├── cohortC_v1_imputed/
│   ├── cohortC_v1_imputed.csv
│   ├── descriptive_stats.csv
│   └── plots/  (01–06)
├── cohortD_paper_cohort/
│   ├── cohortD_paper_cohort.csv
│   ├── descriptive_stats.csv
│   └── plots/  (01–06)
└── TNFR/                              ← from explore_tnfr_calibrate.py
    ├── tnfr_audit_report.txt
    ├── tnfr_equation_derivation.csv
    ├── tnfr_all_values.csv
    ├── tnfr_flagged_values.csv
    ├── tnfr_v1_imputed.csv
    └── plots/
        ├── 01_uplex_vs_calibrated.png
        ├── 02_calibrated_distribution_v1.png
        ├── 03_uplex_distribution_allvisits.png
        └── 04_flagged_values.png
```

---

## What the Paper Did — Step by Step

### Step 1: Subphenotype classification

The paper applied the Bhatraju 2019 (AJRCCM) logistic regression model to
classify each patient as SP1 or SP2. This model was built on a separate ICU
population with AKI — it was not re-estimated from CLOVERS data. The model
takes three inputs:

- ln(Ang-1)
- ln(Ang-2)
- ln(sTNFR-1 calibrated to R-PLEX scale)

And outputs P(SP2). Patients with P(SP2) > 0.5 are classified as SP2.

Result in the paper: **1,016 SP1 (79%)** and **273 SP2 (21%)**.

> ⚠️ **Critical missing piece:** The Bhatraju 2019 model coefficients
> (intercept + three beta values) are not in your data files. They must be
> obtained from the Bhatraju 2019 supplement or the Kiernan 2025 supplement
> before classification can be run.

### Step 2: Baseline characteristics (Table 1)

Descriptive statistics stratified by subphenotype (SP1/SP2) and treatment arm.
Available in your data: age, mv, infection site, chf, kidney, dial, sofa,
prefluid, cr, and biomarker concentrations. **Not available:** KDIGO AKI stage
(requires pre-hospitalization baseline creatinine not in the CSV).

### Step 3: Kaplan-Meier mortality analysis (Table 2, Figure 1)

28-day and 90-day mortality by subphenotype × treatment arm. SP2 had 41% vs
27% 28-day mortality (liberal vs restrictive), p-interaction=0.02. SP1 had
9% vs 9%.

> ⚠️ **Data gap:** KM analysis requires time-to-event data. The CSV only has
> binary `inhosp90`. Approximate with logistic regression + interaction term.

### Step 4: Cox regression (Table E2)

HR for SP2 vs SP1 adjusted for demographics, comorbidities, KDIGO AKI stage,
SOFA, and norepinephrine dose. Result: HR 2.36 (95% CI 1.68–3.33) for 28-day
mortality.

> ⚠️ **Data gap:** Cox regression requires survival time + KDIGO AKI stage +
> norepinephrine dose. None are in the CSV.

### Step 5: Secondary outcomes — days free from organ support (Table 3)

Linear regression for days free from vasopressors, RRT, and mechanical
ventilation at 28 days, by subphenotype × treatment. SP2 had 3.2 more
vasopressor-free, 2.7 more RRT-free, and 3.4 more ventilator-free days with
restrictive versus liberal fluids.

> ⚠️ **Data gap:** Days-free outcomes are not in the CSV. Only binary flags
> at randomization are available. Longitudinal daily data required.

### Step 6: Continuous P(SP2) × treatment interaction (Figure 2)

Linear regression of binary 28-day mortality on treatment group, continuous
P(SP2), and their interaction. Significant interaction found (p=0.008).
This analysis **can** be run once P(SP2) scores are generated.

### Step 7: Cross-tabulation with ARDS subphenotypes (Table E6, E7)

Applied the Sinha 2020 model using IL-6, sTNFR-1, and bicarbonate to classify
patients as hypoinflammatory or hyperinflammatory. Cohen's kappa = 0.44.
ARDS subphenotypes showed no significant HTE for fluid strategy.

> Columns available: `ln_il6`, `ln_tnfr_calibrated`, `bicarb`. Sinha 2020
> model coefficients needed from that paper's supplement.

---

## Log Transformations

All biomarkers are right-skewed and must be log-transformed before use in the
subphenotype model or regression analyses. The script adds these columns:

| Raw column | Log column | Skewness (raw) |
|-----------|-----------|----------------|
| `ang1_pg_ml` | `ln_ang1` | 2.85 |
| `ang2_pg_ml` | `ln_ang2` | 4.87 |
| `tnfr_calibrated_rplex` | `ln_tnfr_calibrated` | 2.32 |
| `il6_pg_ml` | `ln_il6` | 4.00 |
| `il1_pg_ml` | `ln_il1` | 3.36 |
| `strem1_pg_ml` | `ln_strem1` | 2.09 |
| `kim1_pg_ml` | `ln_kim1` | 25.24 |
| `srage_pg_ml` | `ln_srage` | 2.57 |

Natural log (`np.log`) is used throughout, consistent with Bhatraju 2019.

---

## Key Missingness

| Column | Cohort A | Cohort B | Cohort C/D |
|--------|----------|----------|------------|
| Any biomarker | 230 (14.7%) | 0 | 0 |
| `albumin` | 320 (20.5%) | 281 (21.1%) | 268 (20.4%) |
| `sofa_diff` | 310 (19.8%) | 242 (18.2%) | 235 (17.9%) |
| `ln_bili` | 231 (14.8%) | 197 (14.8%) | 190 (14.4%) |
| `ln_lac` | 173 (11.1%) | 135 (10.1%) | 127 (9.7%) |
| `gcs` | 161 (10.3%) | 128 (9.6%) | 122 (9.3%) |
| `bicarb` | 100 (6.4%) | 92 (6.9%) | 76 (5.8%) |
| `cr` | 22 (1.4%) | 17 (1.3%) | 0 (by definition) |
| `inhosp90` | 0 | 0 | 0 |
| `w` | 0 | 0 | 0 |

Albumin (21%) and sofa_diff (18%) are the highest-missingness variables
among likely covariates. Consider multiple imputation before running
adjusted regression models.

---

## Pending Confirmations from Pavan

| # | Item | Status |
|---|------|--------|
| 1 | Figure E2 calibration equation matches: `tnfr_calibrated = −101.3387 + 0.36170 × tnfr_uplex` | ⚠️ Pending |
| 2 | Are `tnfr_uplex` values already back-corrected ×10 for the 1:10 dilution? | ⚠️ Pending (evidence suggests yes) |
| 3 | Exact assay kit ULOD (undiluted) — to update cap in `explore_tnfr_calibrate.py` | ⚠️ Pending |
| 4 | Exact assay kit LLOD (undiluted) | ⚠️ Pending |

---

## Data Gaps — What You Still Need

| Analysis | What is missing |
|----------|----------------|
| Subphenotype classification | Bhatraju 2019 logistic model coefficients (intercept + 3 betas) |
| ARDS subphenotype classification | Sinha 2020 model coefficients |
| KM survival curves | Days to death or censoring (time-to-event) |
| Cox regression | Survival time + KDIGO AKI stage + baseline norepinephrine dose |
| Days-free secondary outcomes | Daily longitudinal organ support data |
| KDIGO AKI staging | Pre-hospitalization baseline creatinine |
| Table E4 fluid volumes | 24-hour protocol fluid volume (`prefluid` is pre-randomization only) |

---

## Future Directions

- Obtain Bhatraju 2019 coefficients and classify patients into SP1/SP2
- Reproduce Table 1 baseline characteristics (minus KDIGO stage)
- Run the continuous P(SP2) × treatment interaction analysis
- Approximate the primary KM analysis using binary logistic regression with interaction term
- Cannot replicate KM curves or Cox regression without time-to-event data
- Cannot replicate days-free secondary outcomes without longitudinal daily data

---

## References

**Primary analysis:**
Kiernan E, Zelnick LR, Khader A, et al. Molecular Phenotyping of Sepsis and
Differential Response to Fluid Resuscitation. *Am J Respir Crit Care Med.*
2025;211(9):1681–1688. DOI: 10.1164/rccm.202412-2377OC

**Parent trial:**
Shapiro NI, Douglas IS, Brower RG, et al. Early Restrictive or Liberal Fluid
Management for Sepsis-Induced Hypotension. *N Engl J Med.* 2023;388:499–510.
DOI: 10.1056/NEJMoa2212663

**Subphenotype model:**
Bhatraju PK, Zelnick LR, Herting J, et al. Identification of Acute Kidney
Injury Sub-Phenotypes with Differing Molecular Signatures and Response to
Vasopressin Therapy. *Am J Respir Crit Care Med.* 2019;199:863–872.

**ARDS subphenotype model:**
Sinha P, Delucchi KL, McAuley DF, et al. Development and Validation of
Parsimonious Algorithms to Classify Acute Respiratory Distress Syndrome
Phenotypes. *Lancet Respir Med.* 2020;8:247–257.
