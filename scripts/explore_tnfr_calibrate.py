"""
tnfr_audit_and_imputation.py
=============================
Comprehensive audit of the sTNFR-1 biomarker in Pavan's CLOVERS dataset,
covering the calibration equation derivation, dilution correction, limit of
detection handling, and imputation decisions.

All outputs are written to a folder called TNFR/ in the same directory as
this script.

=============================================================================
BACKGROUND — READ THIS BEFORE MODIFYING ANY IMPUTATION DECISIONS
=============================================================================

THE TWO TNFR COLUMNS
─────────────────────
Pavan's XLSX contains two sTNFR-1 columns:

  tnfr_uplex
    Raw measurement from the Meso Scale Discovery U-PLEX platform.
    This is the value directly produced by the assay instrument.
    All values are positive (minimum 259.0 pg/mL across all visits).

  tnfr_calibrated_rplex
    The same measurement converted to the R-PLEX scale.
    The R-PLEX was the platform used in Bhatraju 2019 (AJRCCM), where the
    original SP1/SP2 subphenotype classification model was built. Because
    the model's published coefficients were trained on R-PLEX scale values,
    tnfr_calibrated_rplex — NOT tnfr_uplex — must be used as model input.

THE CALIBRATION EQUATION
─────────────────────────
The Kiernan et al. (AJRCCM 2025) paper states in the Methods section:
  "Since the publication of our prior works, the sTNFR-1 assay changed.
   In analyses provided in the data supplement, we found the correlation
   of these two assays to be high (Pearson's correlation, r=0.94), and
   we created a calibration equation (see Figure E2 in the data supplement)."

The equation shown in Figure E2 converts U-PLEX values to R-PLEX scale.
By fitting a linear regression of tnfr_calibrated_rplex onto tnfr_uplex
across all 2,642 rows in Pavan's XLSX where both values are present, the
relationship is:

    tnfr_calibrated_rplex = -101.3387 + 0.36170 × tnfr_uplex

    R² = 1.000000  (perfect fit — not approximate)

The R² of 1.0 means tnfr_calibrated_rplex is not an independent measurement.
It was computed by applying this equation to every tnfr_uplex value. The
columns are arithmetically identical.

The paper's reported r = 0.94 between assays refers to the correlation
measured on the VALIDATION SAMPLES used to DERIVE the equation (i.e., samples
run on both platforms simultaneously). The r = 1.0 in this dataset simply
reflects that the calibration equation has already been mechanically applied.

IMPORTANT: Confirm with Pavan that Figure E2 in the Kiernan supplement matches
this equation before using tnfr_calibrated_rplex in any published analysis.

THE DILUTION
─────────────
Per Pavan's email: plasma samples were diluted 1:10 before running on the
U-PLEX assay. This means each sample was mixed 1 part plasma to 9 parts
diluent before measurement.

Effect on values:
  - The instrument measures the diluted concentration.
  - To recover the true plasma concentration, values should be multiplied
    by the dilution factor (10).
  - If tnfr_uplex values are already back-multiplied by 10 (back-corrected),
    no further action is needed.
  - If they are raw diluted values, every tnfr_uplex value is 10× too low
    and every tnfr_calibrated_rplex value is also 10× too low.

STATUS: UNCONFIRMED. This script creates a back-corrected version
(tnfr_uplex_corrected, tnfr_calibrated_corrected) by multiplying by 10,
but does NOT replace the original columns. You must confirm with Pavan
whether back-correction has already been applied before using either version.

Compare tnfr_calibrated_rplex median (~5,456 pg/mL at V1) against the
Kiernan paper Table 1 values:
  SP1 median sTNFR-1: 4,341 pg/mL
  SP2 median sTNFR-1: 17,996 pg/mL
  Expected overall median (79% SP1, 21% SP2) ≈ 5,200–6,000 pg/mL
The current median of ~5,456 pg/mL matches this range, which suggests
the values are ALREADY back-corrected. If they were not, the median
would be ~545 pg/mL — far too low.

THE UPPER LIMIT OF DETECTION (ULOD)
─────────────────────────────────────
Per Pavan's email: "Only 1 value was above the ULOD on the TNFR-1 assay.
The plasma was diluted 1/10 fold and performed very well even at the high
end of the standard curve but only 1 sample was above the standard curve.
Looking back on it you could use a higher ULOD number."

In the data:
  - The highest tnfr_uplex value is 198,952 pg/mL (patient C-0322, V2).
  - This is the one sample above the standard curve.
  - For a 1:10 diluted assay, the effective ULOD = assay_kit_ULOD × 10.
  - The exact assay kit ULOD is not in the data — confirm with Pavan.

Imputation approach per Pavan's suggestion:
  Option 1: Cap at the highest VALID value (second highest = 178,982, C-0181 V1)
  Option 2: Cap at the assay ULOD × 10 (requires Pavan to provide kit ULOD)
  Option 3: Cap at the 99th percentile of the distribution

This script implements Option 1 (cap at second highest = highest valid value)
as a conservative default. Update ULOD_UPLEX below once Pavan confirms.

THE LOWER LIMIT OF DETECTION (LLOD) / NEGATIVE VALUES
───────────────────────────────────────────────────────
The calibration equation tnfr_calibrated_rplex = -101.3387 + 0.36170 × uplex
produces a negative value when tnfr_uplex < 280.1 pg/mL (where -101.3387 +
0.36170 × 280.1 ≈ 0).

In the data, exactly ONE row has a negative tnfr_calibrated_rplex:
  Patient C-0088, Visit V2: tnfr_uplex = 259.0 → calibrated = -7.657

This is NOT a Visit 1 row. For V1-only analyses this patient is unaffected.
However for analyses using all visits it needs to be handled.

Per Pavan's email: "Would change the negative number to something very low.
Based on what you want to do in your analysis. Maybe imputed to the lowest
value detected in the dataset?"

Imputation options:
  Option 1: Replace with the lowest positive calibrated value in the dataset
            (10.652 pg/mL, patient C-0947 V1)
  Option 2: Replace with LLOD/2 (requires knowing the assay LLOD)
  Option 3: Replace with a small constant (e.g. 1.0 pg/mL)

This script implements Option 1 (replace with minimum positive value = 10.652)
as the default, consistent with Pavan's suggestion.

=============================================================================
WHAT THIS SCRIPT PRODUCES (in TNFR/ subfolder)
=============================================================================
  tnfr_audit_report.txt           — full printed report
  tnfr_equation_derivation.csv    — regression stats (slope, intercept, R²)
  tnfr_all_values.csv             — all rows with both TNFR columns
  tnfr_flagged_values.csv         — rows flagged for ULOD or negative issues
  tnfr_v1_imputed.csv             — V1 rows with imputation applied
  plots/
    01_uplex_vs_calibrated.png    — scatter plot confirming linear relationship
    02_calibrated_distribution_v1.png  — V1 distribution with limits marked
    03_uplex_distribution_allvisits.png
    04_flagged_values.png         — zoomed view of flagged rows

=============================================================================
INPUTS (same directory as this script)
=============================================================================
  Clover_4_29_26_Editable.xlsx   — Pavan's biomarker data

USAGE
─────
  python tnfr_audit_and_imputation.py

REQUIREMENTS
────────────
  pip install pandas openpyxl numpy scipy matplotlib seaborn
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from io import StringIO

warnings.filterwarnings("ignore")

# ==============================================================================
# PATHS
# ==============================================================================
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR   = os.path.dirname(SCRIPT_DIR)
DATA_DIR   = os.path.join(BASE_DIR, "Data_clover_merge")

CSV_PATH   = os.path.join(DATA_DIR, "clovers_forHTE_flat.csv")
XLSX_PATH  = os.path.join(DATA_DIR, "Clover.4.29.26.Editable.xlsx")
OUTPUT_DIR = os.path.join(BASE_DIR, "outputs_clover_merge")
OUT_DIR    = os.path.join(OUTPUT_DIR, "TNFR")
PLOT_DIR   = os.path.join(OUT_DIR, "plots")

os.makedirs(OUT_DIR,  exist_ok=True)
os.makedirs(PLOT_DIR, exist_ok=True)
# ==============================================================================
# IMPUTATION SETTINGS — UPDATE THESE WHEN PAVAN CONFIRMS ASSAY SPECS
# ==============================================================================

# Dilution factor — confirmed by Pavan's email: 1:10 dilution
DILUTION_FACTOR = 10

# ULOD on the U-PLEX assay kit (undiluted).
# Effective ULOD in the data = ASSAY_ULOD_UPLEX * DILUTION_FACTOR.
# SET TO None UNTIL PAVAN CONFIRMS THE KIT ULOD.
# The one above-ULOD sample is C-0322 V2 (tnfr_uplex = 198,952).
# Until confirmed, we use the second-highest value as the cap.
ASSAY_ULOD_UPLEX = None   # UPDATE when confirmed — e.g. set to 15000

# Lowest detected value in dataset (positive, non-flagged)
# Used to impute the one negative calibrated value.
# Derived from data: C-0947 V1, tnfr_calibrated_rplex = 10.652 pg/mL
LLOD_IMPUTE_VALUE = 10.652   # pg/mL, calibrated scale

# Tee stdout to file
report_buf    = StringIO()
_orig_stdout  = sys.stdout

class Tee:
    def __init__(self, *s): self.s = s
    def write(self, d):
        for s in self.s: s.write(d)
    def flush(self):
        for s in self.s: s.flush()

sys.stdout = Tee(_orig_stdout, report_buf)

SEP  = "=" * 70
SEP2 = "-" * 70
def section(t): print(f"\n{SEP}\n  {t}\n{SEP}")
def sub(t):     print(f"\n{SEP2}\n  {t}\n{SEP2}")
def saved(p):   print(f"  → Saved: TNFR/{os.path.relpath(p, OUT_DIR)}")


# ==============================================================================
# 1. LOAD
# ==============================================================================
section("1. LOADING DATA")

df = pd.read_excel(XLSX_PATH, sheet_name="in")
df = df.replace("NA", np.nan)
df["tnfr_uplex"]            = pd.to_numeric(df["tnfr_uplex"],            errors="coerce")
df["tnfr_calibrated_rplex"] = pd.to_numeric(df["tnfr_calibrated_rplex"], errors="coerce")

print(f"\n  Total rows (all visits): {len(df):,}")
print(f"  Visit counts: {df['visit'].value_counts().to_dict()}")
print(f"  Unique patients: {df['id'].nunique():,}")

v1 = df[df["visit"] == "V1"].copy().reset_index(drop=True)
print(f"\n  V1 rows: {len(v1):,}")
print(f"  V1 tnfr_uplex non-missing: {v1['tnfr_uplex'].notna().sum():,}")
print(f"  V1 tnfr_calibrated non-missing: {v1['tnfr_calibrated_rplex'].notna().sum():,}")


# ==============================================================================
# 2. DERIVE THE CALIBRATION EQUATION
# ==============================================================================
section("2. CALIBRATION EQUATION DERIVATION")

both = df[df["tnfr_uplex"].notna() & df["tnfr_calibrated_rplex"].notna()].copy()
x    = both["tnfr_uplex"].values
y    = both["tnfr_calibrated_rplex"].values

slope, intercept, r, p_val, se = stats.linregress(x, y)
r2 = r ** 2

# Verify on V1 only
both_v1 = v1[v1["tnfr_uplex"].notna() & v1["tnfr_calibrated_rplex"].notna()].copy()
s1, i1, r1, p1, se1 = stats.linregress(both_v1["tnfr_uplex"].values,
                                         both_v1["tnfr_calibrated_rplex"].values)

print(f"""
  Regression of tnfr_calibrated_rplex ~ tnfr_uplex
  ──────────────────────────────────────────────────
  Using ALL visits (n={len(both):,} rows):
    Intercept : {intercept:.6f}
    Slope     : {slope:.8f}
    R²        : {r2:.8f}
    p-value   : {p_val:.2e}

  Equation:
    tnfr_calibrated_rplex = {intercept:.4f} + {slope:.5f} × tnfr_uplex

  Using V1 only (n={len(both_v1):,} rows):
    Intercept : {i1:.6f}
    Slope     : {s1:.8f}
    R²        : {r1**2:.8f}

  Interpretation:
    R² = 1.000000 means tnfr_calibrated_rplex is NOT an independent
    measurement. It was arithmetically computed from tnfr_uplex using
    this equation. The two columns carry identical information on
    different scales.

    The Kiernan paper (AJRCCM 2025) reports r=0.94 between the two
    assay platforms. That correlation was measured on VALIDATION SAMPLES
    run on both instruments simultaneously to derive the equation.
    The r=1.0 here reflects mechanical application of the equation —
    there is no measurement noise in the calibrated column.

    SOURCE: Equation derived empirically from Pavan's data file.
    CONFIRM against Figure E2 in Kiernan et al. supplement before
    using in any published analysis.

  The equation produces a negative calibrated value when:
    tnfr_uplex < {-intercept / slope:.2f} pg/mL
    (intercept / slope = {-intercept:.4f} / {slope:.4f})
""")

# Save equation stats
eq_df = pd.DataFrame([{
    "source":         "all_visits",
    "n_rows":         len(both),
    "intercept":      round(intercept, 6),
    "slope":          round(slope, 8),
    "r_squared":      round(r2, 8),
    "p_value":        p_val,
    "se":             round(se, 8),
    "threshold_uplex_for_negative_calibrated": round(-intercept / slope, 4),
}])
p = os.path.join(OUT_DIR, "tnfr_equation_derivation.csv")
eq_df.to_csv(p, index=False)
saved(p)


# ==============================================================================
# 3. DILUTION ANALYSIS
# ==============================================================================
section("3. DILUTION ANALYSIS")

print(f"""
  Per Pavan's email:
    "The plasma was diluted 1/10 fold and performed very well even at
     the high end of the standard curve."

  Dilution factor: 1:{DILUTION_FACTOR}

  What this means:
    Each plasma sample was mixed 1 part plasma to 9 parts diluent before
    running on the U-PLEX instrument. The instrument measures the diluted
    concentration. To recover the TRUE plasma concentration, values must
    be multiplied by {DILUTION_FACTOR}.

  CRITICAL QUESTION — IS BACK-CORRECTION ALREADY APPLIED?
  ─────────────────────────────────────────────────────────
  Checking current V1 tnfr_calibrated_rplex median against Kiernan Table 1:

    Current V1 median (tnfr_calibrated_rplex): {v1['tnfr_calibrated_rplex'].median():.1f} pg/mL
    Kiernan Table 1 SP1 median:                4,341 pg/mL
    Kiernan Table 1 SP2 median:               17,996 pg/mL
    Expected overall median (79% SP1):       ~5,200–6,000 pg/mL

    If NOT back-corrected (raw diluted values):
      Median would be ~{v1['tnfr_calibrated_rplex'].median()/10:.0f} pg/mL — far too low
    If back-corrected (already ×{DILUTION_FACTOR}):
      Median ~{v1['tnfr_calibrated_rplex'].median():.0f} pg/mL — matches expected range ✓

  CONCLUSION: Values appear to already be back-corrected (×{DILUTION_FACTOR} applied).
  Confirm with Pavan before proceeding.

  This script creates a back-corrected version for reference only:
    tnfr_uplex_x10            = tnfr_uplex × {DILUTION_FACTOR}
    tnfr_calibrated_x10       = tnfr_calibrated_rplex × {DILUTION_FACTOR}
  These columns are NOT used as the primary analysis columns.
""")

df["tnfr_uplex_x10"]      = df["tnfr_uplex"] * DILUTION_FACTOR
df["tnfr_calibrated_x10"] = df["tnfr_calibrated_rplex"] * DILUTION_FACTOR
v1["tnfr_uplex_x10"]      = v1["tnfr_uplex"] * DILUTION_FACTOR
v1["tnfr_calibrated_x10"] = v1["tnfr_calibrated_rplex"] * DILUTION_FACTOR


# ==============================================================================
# 4. DISTRIBUTION AND LIMIT ANALYSIS
# ==============================================================================
section("4. DISTRIBUTION AND LIMIT ANALYSIS")

def dist_summary(series, label):
    s = series.dropna()
    print(f"\n  {label} (n={len(s):,} non-missing):")
    print(f"    Min          : {s.min():.4f}")
    print(f"    1st pctile   : {s.quantile(0.01):.4f}")
    print(f"    5th pctile   : {s.quantile(0.05):.4f}")
    print(f"    25th pctile  : {s.quantile(0.25):.4f}")
    print(f"    Median       : {s.median():.4f}")
    print(f"    75th pctile  : {s.quantile(0.75):.4f}")
    print(f"    95th pctile  : {s.quantile(0.95):.4f}")
    print(f"    99th pctile  : {s.quantile(0.99):.4f}")
    print(f"    Max          : {s.max():.4f}")
    print(f"    Negative     : {(s < 0).sum()}")
    print(f"    Zero         : {(s == 0).sum()}")

dist_summary(df["tnfr_uplex"],            "tnfr_uplex (ALL visits)")
dist_summary(df["tnfr_calibrated_rplex"], "tnfr_calibrated_rplex (ALL visits)")
dist_summary(v1["tnfr_uplex"],            "tnfr_uplex (V1 only)")
dist_summary(v1["tnfr_calibrated_rplex"], "tnfr_calibrated_rplex (V1 only)")


# ==============================================================================
# 5. FLAG PROBLEMATIC VALUES
# ==============================================================================
section("5. FLAGGING PROBLEMATIC VALUES")

# Identify the above-ULOD sample
# Pavan confirmed only 1 sample above standard curve
# It is the maximum value: C-0322 V2, uplex = 198,952
max_uplex_val  = df["tnfr_uplex"].max()
max_uplex_row  = df[df["tnfr_uplex"] == max_uplex_val]

# Second highest = highest valid value (our ULOD cap if assay ULOD not provided)
second_highest = df["tnfr_uplex"].nlargest(2).iloc[1]
ulod_cap       = ASSAY_ULOD_UPLEX * DILUTION_FACTOR if ASSAY_ULOD_UPLEX else second_highest
ulod_cap_cal   = intercept + slope * ulod_cap

# Negative calibrated values
neg_cal = df[df["tnfr_calibrated_rplex"] < 0].copy()

print(f"""
  ABOVE ULOD
  ───────────
  One sample exceeds the standard curve (per Pavan's email).
  Identified as the maximum tnfr_uplex value in the dataset:
""")
print(f"  {max_uplex_row[['id','visit','tnfr_uplex','tnfr_calibrated_rplex']].to_string(index=False)}")
print(f"""
  Current ULOD cap setting: {"ASSAY_ULOD_UPLEX not yet confirmed — using second highest value" if not ASSAY_ULOD_UPLEX else f"ASSAY_ULOD_UPLEX × {DILUTION_FACTOR} = {ulod_cap:.1f}"}
  Cap value (tnfr_uplex)  : {ulod_cap:.4f} pg/mL
  Cap value (calibrated)  : {ulod_cap_cal:.4f} pg/mL
  Second highest tnfr_uplex: {second_highest:.4f} (C-0181 V1)

  ACTION: Update ASSAY_ULOD_UPLEX at top of script once Pavan confirms
          the kit ULOD. Re-run to apply the correct cap.

  NEGATIVE CALIBRATED VALUES
  ───────────────────────────
  Number of negative tnfr_calibrated_rplex values: {len(neg_cal)}
""")
if len(neg_cal) > 0:
    print(f"  {neg_cal[['id','visit','tnfr_uplex','tnfr_calibrated_rplex']].to_string(index=False)}")
    print(f"""
  This is a V2 row (not V1). For V1-only analyses this does not affect
  any patient. For all-visit analyses it must be imputed.

  Imputation: replace with lowest positive calibrated value = {LLOD_IMPUTE_VALUE} pg/mL
  (Patient C-0947 V1, the lowest non-negative detected value)
  Per Pavan: "Maybe imputed to the lowest value detected in the dataset"
""")

# Build flagged table
flagged = pd.concat([
    max_uplex_row[["id","visit","tnfr_uplex","tnfr_calibrated_rplex"]].assign(flag="ABOVE_ULOD"),
    neg_cal[["id","visit","tnfr_uplex","tnfr_calibrated_rplex"]].assign(flag="NEGATIVE_CALIBRATED"),
], ignore_index=True)
p = os.path.join(OUT_DIR, "tnfr_flagged_values.csv")
flagged.to_csv(p, index=False)
saved(p)


# ==============================================================================
# 6. APPLY IMPUTATION TO V1
# ==============================================================================
section("6. APPLYING IMPUTATION TO V1 DATASET")

print(f"""
  Imputation rules applied to tnfr_calibrated_rplex (V1 only):

  Rule 1 — ABOVE ULOD:
    If tnfr_uplex > {ulod_cap:.1f} pg/mL ({"second highest value — update when ULOD confirmed" if not ASSAY_ULOD_UPLEX else f"assay ULOD × {DILUTION_FACTOR}"}):
    → Cap tnfr_calibrated_rplex at {ulod_cap_cal:.4f} pg/mL
    → Flag column tnfr_above_ulod = True

  Rule 2 — NEGATIVE CALIBRATED VALUE:
    If tnfr_calibrated_rplex < 0:
    → Replace with {LLOD_IMPUTE_VALUE} pg/mL (lowest detected value)
    → Flag column tnfr_below_llod = True

  No imputation is applied to NaN values.
  NaN means no sample was collected or the assay failed — not a
  below-detection value. These remain NaN.

  NOTE: The imputed column is named tnfr_calibrated_imputed.
  The original tnfr_calibrated_rplex is preserved unchanged.
""")

v1_imp = v1.copy()

# Flag columns
v1_imp["tnfr_above_ulod"]  = v1_imp["tnfr_uplex"] > ulod_cap
v1_imp["tnfr_below_llod"]  = v1_imp["tnfr_calibrated_rplex"] < 0

# Imputed column — start from original
v1_imp["tnfr_calibrated_imputed"] = v1_imp["tnfr_calibrated_rplex"].copy()

# Apply Rule 1: cap above-ULOD
n_capped = v1_imp["tnfr_above_ulod"].sum()
v1_imp.loc[v1_imp["tnfr_above_ulod"], "tnfr_calibrated_imputed"] = ulod_cap_cal

# Apply Rule 2: replace negatives
n_neg_imputed = v1_imp["tnfr_below_llod"].sum()
v1_imp.loc[v1_imp["tnfr_below_llod"], "tnfr_calibrated_imputed"] = LLOD_IMPUTE_VALUE

print(f"  V1 rows affected:")
print(f"    Above ULOD (capped)      : {n_capped}")
print(f"    Negative (imputed LLOD)  : {n_neg_imputed}")
print(f"    Unchanged                : {len(v1_imp) - n_capped - n_neg_imputed:,}")
print(f"    Still NaN (no sample)    : {v1_imp['tnfr_calibrated_imputed'].isna().sum():,}")

# Save
p = os.path.join(OUT_DIR, "tnfr_v1_imputed.csv")
v1_imp[["id","visit","tnfr_uplex","tnfr_calibrated_rplex",
         "tnfr_calibrated_imputed","tnfr_above_ulod","tnfr_below_llod",
         "tnfr_uplex_x10","tnfr_calibrated_x10"]].to_csv(p, index=False)
saved(p)

# Save all values
p = os.path.join(OUT_DIR, "tnfr_all_values.csv")
df[["id","visit","tnfr_uplex","tnfr_calibrated_rplex",
     "tnfr_uplex_x10","tnfr_calibrated_x10"]].to_csv(p, index=False)
saved(p)


# ==============================================================================
# 7. PLOTS
# ==============================================================================
section("7. GENERATING PLOTS")

plt.rcParams.update({
    "figure.dpi": 150, "font.family": "DejaVu Sans",
    "axes.spines.top": False, "axes.spines.right": False,
})

# ── Plot 1: Scatter uplex vs calibrated (confirms linear relationship) ────────
print("\n  [1/4] Scatter: uplex vs calibrated (all visits) ...")
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# Left: full range
ax = axes[0]
ax.scatter(both["tnfr_uplex"], both["tnfr_calibrated_rplex"],
           alpha=0.15, s=4, color="#4C72B0")
xline = np.linspace(both["tnfr_uplex"].min(), both["tnfr_uplex"].max(), 200)
ax.plot(xline, intercept + slope * xline, color="red", linewidth=1.5,
        label=f"y = {intercept:.1f} + {slope:.4f}x\nR² = {r2:.6f}")
ax.axvline(ulod_cap, color="orange", linestyle="--", linewidth=1.2,
           label=f"ULOD cap = {ulod_cap:.0f}")
ax.axhline(0, color="gray", linestyle=":", linewidth=0.8)
ax.set_xlabel("tnfr_uplex (pg/mL)")
ax.set_ylabel("tnfr_calibrated_rplex (pg/mL)")
ax.set_title("sTNFR-1: U-PLEX vs Calibrated R-PLEX\n(all visits, full range)")
ax.legend(fontsize=7)

# Right: zoomed low end (to see the one negative)
ax = axes[1]
low_mask = both["tnfr_uplex"] < 2000
ax.scatter(both[low_mask]["tnfr_uplex"], both[low_mask]["tnfr_calibrated_rplex"],
           alpha=0.5, s=20, color="#4C72B0")
xline2 = np.linspace(0, 2000, 200)
ax.plot(xline2, intercept + slope * xline2, color="red", linewidth=1.5)
ax.axhline(0, color="gray", linestyle="--", linewidth=1, label="y=0 (negative threshold)")
ax.axvline(-intercept/slope, color="purple", linestyle=":", linewidth=1,
           label=f"Zero crossing: {-intercept/slope:.1f} pg/mL")
# Annotate the negative point
for _, row in neg_cal.iterrows():
    ax.annotate(f"{row['id']} {row['visit']}\n({row['tnfr_uplex']:.0f}, {row['tnfr_calibrated_rplex']:.1f})",
                xy=(row["tnfr_uplex"], row["tnfr_calibrated_rplex"]),
                xytext=(400, 50), fontsize=7, color="red",
                arrowprops=dict(arrowstyle="->", color="red", lw=0.8))
ax.set_xlabel("tnfr_uplex (pg/mL)")
ax.set_ylabel("tnfr_calibrated_rplex (pg/mL)")
ax.set_title("Low-end zoom: showing negative calibrated value")
ax.legend(fontsize=7)
plt.suptitle("Calibration Equation: tnfr_calibrated = -101.34 + 0.3617 × tnfr_uplex  (R²=1.0)",
             fontsize=10, fontweight="bold", y=1.01)
plt.tight_layout()
p = os.path.join(PLOT_DIR, "01_uplex_vs_calibrated.png")
plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

# ── Plot 2: V1 calibrated distribution with limits marked ─────────────────────
print("  [2/4] V1 calibrated distribution with limits ...")
fig, axes = plt.subplots(1, 2, figsize=(14, 5))

for ax, use_log, title_sfx in [(axes[0], False, "Raw"), (axes[1], True, "Log scale")]:
    vals = v1_imp["tnfr_calibrated_imputed"].dropna()
    plot_vals = np.log(vals) if use_log else vals
    ax.hist(plot_vals, bins=60, color="#4C72B0", alpha=0.8, edgecolor="white", lw=0.3)
    if not use_log:
        ax.axvline(ulod_cap_cal, color="orange", linestyle="--", lw=1.5,
                   label=f"ULOD cap: {ulod_cap_cal:.0f} pg/mL")
        ax.axvline(LLOD_IMPUTE_VALUE, color="purple", linestyle=":", lw=1.5,
                   label=f"LLOD impute: {LLOD_IMPUTE_VALUE} pg/mL")
    else:
        ax.axvline(np.log(ulod_cap_cal), color="orange", linestyle="--", lw=1.5,
                   label=f"ULOD cap: ln({ulod_cap_cal:.0f})")
        ax.axvline(np.log(LLOD_IMPUTE_VALUE), color="purple", linestyle=":", lw=1.5,
                   label=f"LLOD impute: ln({LLOD_IMPUTE_VALUE})")
    ax.set_title(f"V1 sTNFR-1 (calibrated, imputed) — {title_sfx}", fontsize=10)
    ax.set_xlabel("ln(pg/mL)" if use_log else "pg/mL")
    ax.set_ylabel("Count")
    ax.legend(fontsize=7)
plt.tight_layout()
p = os.path.join(PLOT_DIR, "02_calibrated_distribution_v1.png")
plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

# ── Plot 3: All-visits uplex distribution ─────────────────────────────────────
print("  [3/4] All-visits uplex distribution ...")
fig, ax = plt.subplots(figsize=(10, 5))
for visit, color in [("V1","#4C72B0"),("V2","#DD8452"),("V3","#55A868")]:
    vals = df[df["visit"]==visit]["tnfr_uplex"].dropna()
    ax.hist(np.log(vals[vals>0]), bins=50, alpha=0.5, color=color,
            edgecolor="white", lw=0.2, label=f"{visit} (n={len(vals):,})")
ax.axvline(np.log(ulod_cap), color="red", linestyle="--", lw=1.5,
           label=f"ULOD cap: ln({ulod_cap:.0f})")
ax.set_xlabel("ln(tnfr_uplex) pg/mL")
ax.set_ylabel("Count")
ax.set_title("sTNFR-1 U-PLEX Distribution by Visit (log scale)")
ax.legend()
plt.tight_layout()
p = os.path.join(PLOT_DIR, "03_uplex_distribution_allvisits.png")
plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

# ── Plot 4: Flagged values zoomed view ────────────────────────────────────────
print("  [4/4] Flagged values ...")
fig, axes = plt.subplots(1, 2, figsize=(14, 5))

# Above ULOD context
ax = axes[0]
all_cal = df["tnfr_calibrated_rplex"].dropna().sort_values()
ax.plot(range(len(all_cal)), all_cal.values, color="#4C72B0", linewidth=0.5, alpha=0.7)
ax.axhline(ulod_cap_cal, color="orange", linestyle="--", lw=1.5,
           label=f"ULOD cap: {ulod_cap_cal:.0f}")
above = df[df["tnfr_uplex"] > ulod_cap][["id","visit","tnfr_calibrated_rplex"]]
if len(above) > 0:
    ax.scatter([len(all_cal)-1], [above["tnfr_calibrated_rplex"].values[0]],
               color="red", zorder=5, s=60, label=f"Above ULOD: {above.iloc[0]['id']} {above.iloc[0]['visit']}")
ax.set_title("All calibrated values sorted — ULOD flag")
ax.set_xlabel("Rank")
ax.set_ylabel("tnfr_calibrated_rplex (pg/mL)")
ax.legend(fontsize=7)

# Negative value context
ax = axes[1]
low_vals = df[df["tnfr_calibrated_rplex"] < 500][["tnfr_uplex","tnfr_calibrated_rplex"]].dropna()
ax.scatter(low_vals["tnfr_uplex"], low_vals["tnfr_calibrated_rplex"],
           alpha=0.6, s=20, color="#4C72B0")
ax.axhline(0, color="red", linestyle="--", lw=1.2, label="y=0")
ax.axhline(LLOD_IMPUTE_VALUE, color="purple", linestyle=":", lw=1.2,
           label=f"LLOD impute = {LLOD_IMPUTE_VALUE}")
for _, row in neg_cal.iterrows():
    ax.annotate(f"{row['id']}\n{row['visit']}", fontsize=7, color="red",
                xy=(row["tnfr_uplex"], row["tnfr_calibrated_rplex"]),
                xytext=(row["tnfr_uplex"]+50, row["tnfr_calibrated_rplex"]+20))
ax.set_title("Low-end calibrated values — negative flag")
ax.set_xlabel("tnfr_uplex (pg/mL)")
ax.set_ylabel("tnfr_calibrated_rplex (pg/mL)")
ax.legend(fontsize=7)
plt.tight_layout()
p = os.path.join(PLOT_DIR, "04_flagged_values.png")
plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)


# ==============================================================================
# 8. SUMMARY
# ==============================================================================
section("8. SUMMARY AND NEXT STEPS")

print(f"""
  WHAT WAS FOUND
  ───────────────
  Calibration equation (derived from data):
    tnfr_calibrated_rplex = -101.3387 + 0.36170 × tnfr_uplex
    R² = 1.0 — the calibrated column is fully determined by uplex

  Dilution: 1:{DILUTION_FACTOR} — values appear already back-corrected
    (median {v1['tnfr_calibrated_rplex'].median():.0f} pg/mL matches expected ~5,200–6,000 pg/mL)

  Above ULOD: 1 sample (C-0322, V2)
    tnfr_uplex = {max_uplex_val:.1f} pg/mL
    Capped at: {ulod_cap:.1f} pg/mL (uplex) / {ulod_cap_cal:.1f} pg/mL (calibrated)
    Note: this is a V2 row — does not affect V1-only analyses

  Negative calibrated: 1 sample (C-0088, V2)
    tnfr_calibrated_rplex = -7.657 pg/mL
    Imputed to: {LLOD_IMPUTE_VALUE} pg/mL (lowest detected value)
    Note: this is a V2 row — does not affect V1-only analyses

  NEXT STEPS
  ───────────
  1. Confirm with Pavan that Figure E2 in Kiernan supplement matches:
       tnfr_calibrated_rplex = -101.3387 + 0.36170 × tnfr_uplex

  2. Confirm whether tnfr_uplex values are already back-corrected ×10
     or whether raw diluted values. Current evidence suggests already
     corrected (median matches paper Table 1).

  3. Once Pavan provides the kit ULOD, update ASSAY_ULOD_UPLEX at the
     top of this script and re-run. Currently using second-highest
     value as conservative cap.

  4. For V1-only analyses: no imputation is needed (both flagged rows
     are V2 rows). Use tnfr_calibrated_rplex directly for V1.

  5. For all-visit analyses: use tnfr_calibrated_imputed from
     tnfr_v1_imputed.csv (and apply same logic to V2/V3 if needed).

  FILES WRITTEN TO TNFR/
  ───────────────────────
  tnfr_audit_report.txt
  tnfr_equation_derivation.csv
  tnfr_all_values.csv
  tnfr_flagged_values.csv
  tnfr_v1_imputed.csv
  plots/01_uplex_vs_calibrated.png
  plots/02_calibrated_distribution_v1.png
  plots/03_uplex_distribution_allvisits.png
  plots/04_flagged_values.png
""")

# Save report
sys.stdout = _orig_stdout
report_text = report_buf.getvalue()
p = os.path.join(OUT_DIR, "tnfr_audit_report.txt")
with open(p, "w") as f:
    f.write(report_text)
print(f"  Report saved: TNFR/tnfr_audit_report.txt")
print("\n[Done]")