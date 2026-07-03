"""
Clover_merge_biomarker.py
==========================
Merges the CLOVERS clinical data (clovers_forHTE_flat.csv, Victor Talisa)
with the biomarker data (Clover.4.29.26.Editable.xlsx, Pavan Bhatraju).

Produces four cohorts, each with their own output folder, plus plots,
descriptive stats, missingness tables, characteristics tables, violin plots
by treatment arm, and Spearman correlation matrices.

===============================================================================
CREATION OF FOUR DISINCT PT COHORTS 
===============================================================================

  Cohort A — cohortA_all_participants/
    All 1,563 CLOVERS trial patients from Victor's CSV.
    V1 biomarkers left-joined on id. Patients without plasma have NaN
    in all biomarker columns. No exclusion of patients and no imputation on any data for any reason. 
    Purpose: create a full data table for the trial population as a reference.

  Cohort B — cohortB_v1_raw/
    Patients with ANY V1 biomarker value present (n=1340)
    No imputation, this includes 7 patients whose multiplexed SP panel failed (KIM-1 present, SP biomarkers NaN).
    Purpose: Raw dataset. Shows missigness patterns and who has V1 biomarker data. Used for analyses that require raw values and can handle missingness (e.g. complete-case, multiple imputation, or models that can handle NaN directly).

  Cohort C — cohortC_v1_imputed/
    Cohort B with full imputation applied:
      - tnfr_calibrated_rplex: above ULOD is  capped at second-highest valid value
      - tnfr_calibrated_rplex: negative (below LLOD) so the min detected value (10.652)
      - il1_pg_ml: below detection (LLOD) the  min detected value in V1
      - srage_pg_ml: below detection (LLOD) the min detected value in V1
      - Clinical variables: NOT imputed. Handle downstream with complete-case
        analysis or multiple imputation as appropriate.
      - 7 failed-panel patients: KEPT but flagged with sp_panel_failed = True
    Adds ln_ log-transformed columns for all biomarkers.
    Purpose to be an imputed dataset for analyses where that's appropriate.
   importantly, there's a print of Cohort C vs B and you can visualize exactly what the imputation changes

  Cohort D — cohortD_paper_cohort/
    Cohort C with the 7 failed-panel patients dropped and creatinine is needed.
    the intention behind creation is to mirrors Kiernan et al. (AJRCCM 2025) inclusion criteria (paper n=1,289).
    Cohort D vs C shows exactly who gets dropped and why.

===============================================================================
SP MODEL BIOMARKERS
===============================================================================
The Bhatraju 2019 subphenotype model uses three inputs:
    ang1_pg_ml, ang2_pg_ml, tnfr_calibrated_rplex

===============================================================================
TNFR-1 CALIBRATION NOTES
===============================================================================

Two sTNFR-1 columns exist in Pavan's XLSX:

  tnfr_uplex
    Raw measurement from the MSD U-PLEX platform. Diluted 1:10 before assay.
   I believe that the values in the xlsx appear already back-corrected ×10 (V1 median ~5,456 pg/mL matches
    expected range from Kiernan Table 1)

  tnfr_calibrated_rplex
    Converted to R-PLEX scale using the calibration equation derived from data:
      tnfr_calibrated_rplex = -101.3387 + 0.36170 × tnfr_uplex  (R²=1.0)

    *** IDK AND I ACTUALLY NEED TO CONFIRM IF THE equation matches Figure E2 in Kiernan supplement; it was absent from the supplement i saw  ***

ULOD (1 sample above standard curve,  V2 only, does not affect V1):
    C-0322, V2: tnfr_uplex = 198,952 pg/mL
    Capped at second-highest valid value until Pavan confirms kit ULOD
    *** UPDATE ASSAY_ULOD_UPLEX when Pavan confirms I DO NOT HAVE THE APPROPRIATE DATA TO CONFIRM ***

NEGATIVE CALIBRATED VALUE (1 sample is in V2 only so it actually not affect V1):
    C-0088, V2: tnfr_calibrated_rplex = -7.657 pg/mL.
    Imputed to 10.652 pg/mL which is the lowest detected value, C-0947 V1
    Per Pavan: "Maybe imputed to the lowest value detected in the dataset."

NET EFFECT ON V1: Both TNFR flags are V2 rows so don't impact. 

===============================================================================
TREATMENT of FLUID VS NOT (????)
===============================================================================
    w = 0 → Restrictive Fluid Group  (n=782)
    w = 1 → Liberal Fluid Group      (n=781)
    I tried to examine this by comparing these values against rand_trt in DATASET.csv
    - Variable not in BIOLINCC data dictionary
    - its derived from rand_trt by Victor Talisa in yw.csv. *** CONFIRM WITH VICTOR, what is w? ***

     - sofa_diff = SOFA score change from baseline to Day 3????????
     - after looknig, I kind of assumed to be d_sofa_gcs_change from derived.sas7bdat
    *** CONFIRM WITH VICTOR ***

===============================================================================
PATHS
===============================================================================
Script lives in:  /Users/jaspreetsingh/Library/CloudStorage/OneDrive-UniversityofPittsburgh/Clover_Dataset/Clover_Merge/scripts
Inputs live in:   /Users/jaspreetsingh/Library/CloudStorage/OneDrive-UniversityofPittsburgh/Clover_Dataset/Clover_Merge/Data_clover_merge
Outputs go to:    /Users/jaspreetsingh/Library/CloudStorage/OneDrive-UniversityofPittsburgh/Clover_Dataset/Clover_Merge/outputs_clover_merge/

USAGE:
  cd /Users/jaspreetsingh/Library/CloudStorage/OneDrive-UniversityofPittsburgh/Clover_Dataset/Clover_Merge/scripts/
  python Clover_merge_biomarker.py

REQUIREMENTS:
  pip install pandas openpyxl numpy matplotlib seaborn scipy python-docx
"""

import os
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import matplotlib.gridspec as gridspec
import time

warnings.filterwarnings("ignore")

start_time = time.time()
# ==============================================================================
# SET UP PATHS OF INPUT AND OUTPUT
# ==============================================================================
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR   = os.path.dirname(SCRIPT_DIR)
DATA_DIR   = os.path.join(BASE_DIR, "Data_clover_merge")

CSV_PATH  = os.path.join(DATA_DIR, "clovers_forHTE_flat.csv")
XLSX_PATH = os.path.join(DATA_DIR, "Clover.4.29.26.Editable.xlsx")

OUTPUT_DIR = os.path.join(BASE_DIR, "outputs_clover_merge")

DIR_A = os.path.join(OUTPUT_DIR, "cohortA_all_participants")
DIR_B = os.path.join(OUTPUT_DIR, "cohortB_v1_raw")
DIR_C = os.path.join(OUTPUT_DIR, "cohortC_v1_imputed")
DIR_D = os.path.join(OUTPUT_DIR, "cohortD_paper_cohort")

for d in [DIR_A, DIR_B, DIR_C, DIR_D,
          os.path.join(DIR_A, "plots"), os.path.join(DIR_B, "plots"),
          os.path.join(DIR_C, "plots"), os.path.join(DIR_D, "plots")]:
    os.makedirs(d, exist_ok=True)

# ==============================================================================
# IMPUTATION SETTINGS — UPDATE WHEN PAVAN CONFIRMS
# ==============================================================================
DILUTION_FACTOR  = 10
ASSAY_ULOD_UPLEX = None   # kit ULOD (undiluted). Effective = × DILUTION_FACTOR.
                           # Currently using second-highest value as cap.
                           # *** UPDATE when Pavan confirms ***
ASSAY_LLOD_UPLEX = None   # kit LLOD (undiluted). *** UPDATE when Pavan confirms ***

# TNFR: lowest positive calibrated value in dataset (C-0947 V1)
TNFR_LLOD_IMPUTE = 10.652

# IL-1 and sRAGE: set after loading data (min detected value at V1)
# Initialized as None here; computed in Section 2
IL1_LLOD_IMPUTE   = None
SRAGE_LLOD_IMPUTE = None

# ==============================================================================
# COLUMN DEFINITIONS
# ==============================================================================

Paper_MODEL_COLS = [
    "ang1_pg_ml",
    "ang2_pg_ml",
    "tnfr_calibrated_rplex",
]

ALL_BIOMARKER_COLS = [
    "ang1_pg_ml",
    "ang2_pg_ml",
    "tnfr_uplex",
    "tnfr_calibrated_rplex",
    "il6_pg_ml",
    "il1_pg_ml",
    "strem1_pg_ml",
    "kim1_pg_ml",
    "srage_pg_ml",
]

# Exclude tnfr_uplex from plotsand only use caibrstrd column only
PLOT_BIOMARKER_COLS = [
    "ang1_pg_ml",
    "ang2_pg_ml",
    "tnfr_calibrated_rplex",
    "il6_pg_ml",
    "il1_pg_ml",
    "strem1_pg_ml",
    "kim1_pg_ml",
    "srage_pg_ml",
]

BIOMARKER_LABELS = {
    "ang1_pg_ml":            "Ang-1 (pg/mL)",
    "ang2_pg_ml":            "Ang-2 (pg/mL)",
    "tnfr_calibrated_rplex": "sTNFR-1 calibrated (pg/mL)",
    "il6_pg_ml":             "IL-6 (pg/mL)",
    "il1_pg_ml":             "IL-1 (pg/mL)",
    "strem1_pg_ml":          "sTREM-1 (pg/mL)",
    "kim1_pg_ml":            "KIM-1 (pg/mL)",
    "srage_pg_ml":           "sRAGE (pg/mL)",
}

BIOMARKER_SHORTHAND = {
    "ang1_pg_ml":            "Ang-1",
    "ang2_pg_ml":            "Ang-2",
    "tnfr_calibrated_rplex": "sTNFR-1",
    "il6_pg_ml":             "IL-6",
    "il1_pg_ml":             "IL-1",
    "strem1_pg_ml":          "sTREM-1",
    "kim1_pg_ml":            "KIM-1",
    "srage_pg_ml":           "sRAGE",
}

CLINICAL_CONT = [
    "age", "sofa", "cr", "bun", "na", "bicarb",
    "albumin", "hr", "map", "sbp", "temp", "rr",
    "prefluid", "gcs", "charlson", "o2sat",
]

CLINICAL_LABELS = {
    "age": "Age (years)", "sofa": "SOFA score",
    "cr": "Creatinine (mg/dL)", "bun": "BUN (mg/dL)",
    "na": "Sodium (mEq/L)", "bicarb": "Bicarbonate (mEq/L)",
    "albumin": "Albumin (g/dL)", "hr": "Heart rate (bpm)",
    "map": "MAP (mmHg)", "sbp": "SBP (mmHg)",
    "temp": "Temperature (°C)", "rr": "Resp rate (/min)",
    "prefluid": "Pre-randomization fluid (mL)", "gcs": "GCS",
    "charlson": "Charlson score", "o2sat": "O2 saturation (%)",
}

LOG_MAP = {
    "ang1_pg_ml":            "ln_ang1",
    "ang2_pg_ml":            "ln_ang2",
    "tnfr_calibrated_rplex": "ln_tnfr_calibrated",
    "il6_pg_ml":             "ln_il6",
    "il1_pg_ml":             "ln_il1",
    "strem1_pg_ml":          "ln_strem1",
    "kim1_pg_ml":            "ln_kim1",
    "srage_pg_ml":           "ln_srage",
}
LOG_LABELS = {v: f"ln({BIOMARKER_LABELS[k]})" for k, v in LOG_MAP.items()}
LOG_SHORT  = {v: BIOMARKER_SHORTHAND[k] for k, v in LOG_MAP.items()}

TREAT_COLORS = {0: "#4C72B0", 1: "#DD8452"}  # blue=restrictive, orange=liberal
TREAT_LABELS = {0: "Restrictive (w=0)", 1: "Liberal (w=1)"}

_FENCE_COLORS = {"mild": "#C44E52", "extreme": "#8B0000"}


plt.rcParams.update({
    #higher resolution dpi, georgia font could maybe change to serif if georgia not available on other machines
    "figure.dpi": 150, "font.family": "Georgia",
    #remove all borders for asthetics
    # "axes.spines.top": False,
    # "axes.spines.right": False,
    # "axes.spines.left": False,
    # "axes.spines.bottom": False,
    "axes.labelsize": 10, "axes.titlesize": 14, "axes.titleweight": "bold",
    "xtick.labelsize": 9, "ytick.labelsize": 9,
})
COHORT_COLOR = {"A": "#2359AE", "B": "#E85906", "C": "#19612A", "D": "#742527"}

PARTITION  = "=" * 77
PARTITION_2 = "-" * 77
def section(t): print(f"\n{PARTITION}\n  {t}\n{PARTITION}")
def sub(t):     print(f"\n{PARTITION_2}\n  {t}\n{PARTITION_2}")
def saved(p):
    print(f"  Save Location: outputs_clover_merge/{os.path.relpath(p, OUTPUT_DIR)}")


# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================
# for calculation of IQR, there's two primary options: one is scipy and the other is using pandas
#since im already working with pandas, i think it makes more sense to use pandas quantile function to calculate the IQR
#in this calculation, if a missing value is detected, it is automatically ignored in the calculation of the IQR
#it gets skipped by the .dropna() function, which is used to remove missing values from the series before calculating the quantiles

def describe_cohort(df, name):
    """Median / IQR / missingness for every column. No imputation."""
    rows = []
    n = len(df)
    for col in df.columns:
        if col == "id":
            continue
        s = df[col]
        n_miss  = s.isna().sum()
        n_valid = n - n_miss
        pct_miss = 100 * n_miss / n
        is_num = pd.api.types.is_numeric_dtype(s) and not pd.api.types.is_bool_dtype(s)
        if is_num and n_valid > 0:
            q1  = s.quantile(0.25); med = s.quantile(0.50); q3 = s.quantile(0.75)
            iqr = q3 - q1; mn = s.min(); mx = s.max(); sk = s.skew()
        else:
            q1 = med = q3 = iqr = mn = mx = sk = np.nan
        rows.append({
            "cohort": name, "column": col,
            "n_total": n, "n_valid": n_valid,
            "n_missing": n_miss, "pct_missing": round(pct_miss, 1),
            "min":      round(mn,  4) if pd.notna(mn)  else np.nan,
            "Q1":       round(q1,  4) if pd.notna(q1)  else np.nan,
            "median":   round(med, 4) if pd.notna(med) else np.nan,
            "Q3":       round(q3,  4) if pd.notna(q3)  else np.nan,
            "IQR":      round(iqr, 4) if pd.notna(iqr) else np.nan,
            "max":      round(mx,  4) if pd.notna(mx)  else np.nan,
            "skewness": round(sk,  3) if pd.notna(sk)  else np.nan,
        })
    return pd.DataFrame(rows)


def add_log_transforms(df):
    """Add ln_ columns that are log transformed.Prior to transformation, zeros are replaced with NaN to avoid infinity. Missing (Nan) remains missing"""
    for raw_col, log_col in LOG_MAP.items():
        if raw_col in df.columns:
            df[log_col] = np.log(df[raw_col].replace(0, np.nan))
    return df


# ==============================================================================
# PLOT FUNCTIONS (plots 01–10 for every cohort)
# ==============================================================================

def make_plots(df, cohort_label, cohort_dir, title_prefix):
    plot_dir = os.path.join(cohort_dir, "plots")
    color    = COHORT_COLOR[cohort_label]

    # ── 01: Raw biomarker histograms ──────────────────────────────────────────
    avail_bio = [c for c in PLOT_BIOMARKER_COLS if c in df.columns]
    fig, axes = plt.subplots(2, 4, figsize=(18, 8))
    fig.suptitle(f"Raw Biomarker Distributions — {title_prefix}",
                 fontsize=12, fontweight="bold", y=1.01)
    for ax, col in zip(axes.flat, avail_bio):
        vals = df[col].dropna()
        ax.hist(vals, bins=50, color=color, edgecolor="white", lw=0.3, alpha=0.85)
        ax.set_title(BIOMARKER_LABELS.get(col, col), fontsize=9, pad=4)
        ax.set_xlabel("pg/mL", fontsize=8); ax.set_ylabel("Count", fontsize=8)
        ax.text(0.97, 0.95, f"skew={vals.skew():.1f}\nn={len(vals):,}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color="#555")
    for ax in axes.flat[len(avail_bio):]: ax.set_visible(False)
    plt.tight_layout()
    p = os.path.join(plot_dir, "01_biomarker_raw.png")
    plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

    # ── 02: Log-transformed biomarker histograms ──────────────────────────────
    log_avail = [v for k, v in LOG_MAP.items() if k in avail_bio and v in df.columns]
    fig, axes = plt.subplots(2, 4, figsize=(18, 8))
    fig.suptitle(f"Log-Transformed Biomarker Distributions — {title_prefix}",
                 fontsize=12, fontweight="bold", y=1.01)
    for ax, lc in zip(axes.flat, log_avail):
        vals = df[lc].dropna()
        ax.hist(vals, bins=50, color=color, edgecolor="white", lw=0.3, alpha=0.85)
        ax.set_title(LOG_LABELS.get(lc, lc), fontsize=9, pad=4)
        ax.set_xlabel("ln(pg/mL)", fontsize=8); ax.set_ylabel("Count", fontsize=8)
        ax.text(0.97, 0.95, f"skew={vals.skew():.1f}\nn={len(vals):,}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color="#555")
    for ax in axes.flat[len(log_avail):]: ax.set_visible(False)
    plt.tight_layout()
    p = os.path.join(plot_dir, "02_biomarker_log.png")
    plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

    # ── 03: Clinical distributions ────────────────────────────────────────────
    clin  = [c for c in CLINICAL_CONT if c in df.columns]
    nrows = int(np.ceil(len(clin) / 4))
    fig, axes = plt.subplots(nrows, 4, figsize=(18, nrows * 3.5))
    fig.suptitle(f"Clinical Variable Distributions — {title_prefix}",
                 fontsize=12, fontweight="bold", y=1.01)
    for ax, col in zip(axes.flat, clin):
        vals   = df[col].dropna()
        n_miss = df[col].isna().sum()
        ax.hist(vals, bins=40, color=color, edgecolor="white", lw=0.3, alpha=0.85)
        ax.set_title(CLINICAL_LABELS.get(col, col), fontsize=9, pad=4)
        ax.set_xlabel("Value", fontsize=8); ax.set_ylabel("Count", fontsize=8)
        ax.text(0.97, 0.95, f"median={vals.median():.1f}\nmissing={n_miss}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7, color="#555")
    for ax in axes.flat[len(clin):]: ax.set_visible(False)
    plt.tight_layout()
    p = os.path.join(plot_dir, "03_clinical_distributions.png")
    plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

    # ── 04: Missingness heatmap ───────────────────────────────────────────────
    focus    = [c for c in PLOT_BIOMARKER_COLS + CLINICAL_CONT + ["inhosp90","w","sofa_diff"]
                if c in df.columns]
    miss_pct = df[focus].isna().mean() * 100
    fig, ax  = plt.subplots(figsize=(5, len(focus) * 0.38 + 1.5))
    sns.heatmap(miss_pct.to_frame(name="% Missing"), annot=True, fmt=".1f",
                cmap="YlOrRd", linewidths=0.4, linecolor="white",
                cbar_kws={"label": "% Missing", "shrink": 0.5},
                ax=ax, annot_kws={"size": 7})
    ax.set_title(f"Missingness — {title_prefix}", fontsize=10, fontweight="bold", pad=8)
    ax.set_yticklabels(
        [CLINICAL_LABELS.get(c, BIOMARKER_LABELS.get(c, c)) for c in focus],
        fontsize=7, rotation=0)
    plt.tight_layout()
    p = os.path.join(plot_dir, "04_missingness_heatmap.png")
    plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

    # ── 05: SP biomarker pairplot (log scale) ─────────────────────────────────
    sp_log  = [c for c in ["ln_ang1","ln_ang2","ln_tnfr_calibrated","ln_il6"]
               if c in df.columns]
    pair_df = df[sp_log].dropna().copy()
    if len(pair_df) > 10 and len(sp_log) >= 2:
        pair_df.columns = [LOG_SHORT.get(c, c) for c in sp_log]
        g = sns.PairGrid(pair_df, height=2.2, aspect=1.05)
        g.map_upper(sns.scatterplot, alpha=0.2, s=6, color=color)
        g.map_lower(sns.kdeplot, fill=True, alpha=0.4, color=color)
        g.map_diag(sns.histplot, bins=30, color=color, alpha=0.7, kde=True)
        for i in range(len(sp_log)):
            for j in range(len(sp_log)):
                if i < j:
                    valid = pair_df.iloc[:, [i, j]].dropna()
                    if len(valid) > 5:
                        rv, _ = stats.pearsonr(valid.iloc[:, 0], valid.iloc[:, 1])
                        g.axes[i, j].text(0.05, 0.95, f"r={rv:.2f}",
                                          transform=g.axes[i, j].transAxes,
                                          fontsize=8, va="top", color="navy",
                                          fontweight="bold")
        g.figure.suptitle(f"SP Biomarker Pairplot — {title_prefix}",
                          y=1.02, fontsize=11, fontweight="bold")
        p = os.path.join(plot_dir, "05_biomarker_pairplot.png")
        g.figure.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

    # ── 06: Pearson correlation heatmap (log scale) ───────────────────────────
    log_avail2 = [v for v in LOG_MAP.values() if v in df.columns]
    corr_df    = df[log_avail2].dropna()
    if len(corr_df) > 10:
        corr_mat = corr_df.corr(method="pearson")
        clbls    = [LOG_SHORT.get(c, c) for c in log_avail2]
        mask     = np.triu(np.ones_like(corr_mat, dtype=bool), k=1)
        fig, ax  = plt.subplots(figsize=(9, 7))
        sns.heatmap(corr_mat, mask=mask, annot=True, fmt=".2f",
                    cmap="coolwarm", center=0, vmin=-1, vmax=1,
                    linewidths=0.5, linecolor="white",
                    xticklabels=clbls, yticklabels=clbls,
                    ax=ax, annot_kws={"size": 9})
        ax.set_title(f"Pearson Correlations — Log Biomarkers — {title_prefix}",
                     fontsize=10, fontweight="bold", pad=8)
        plt.xticks(fontsize=8, rotation=30, ha="right")
        plt.yticks(fontsize=8, rotation=0)
        plt.tight_layout()
        p = os.path.join(plot_dir, "06_correlations_pearson.png")
        plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

    # ── 07: Violin plots — log biomarkers by treatment arm ────────────────────
    # Shows whether arms are balanced on biomarkers at baseline.
    # Mann-Whitney U p-value annotated per panel.
    # NOTE: These are exploratory balance checks, not hypothesis tests.
    if "w" in df.columns:
        log_v = [v for v in LOG_MAP.values() if v in df.columns]
        ncols  = 4
        nrows_v = int(np.ceil(len(log_v) / ncols))
        fig, axes = plt.subplots(nrows_v, ncols, figsize=(ncols * 4, nrows_v * 4))
        fig.suptitle(f"Biomarker Levels by Treatment Arm (log scale)\n{title_prefix}",
                     fontsize=12, fontweight="bold", y=1.01)
        axes_flat = list(axes.flat) if hasattr(axes, "flat") else [axes]
        for ax, lc in zip(axes_flat, log_v):
            plot_data = df[[lc, "w"]].dropna()
            plot_data = plot_data.copy()
            plot_data["arm"] = plot_data["w"].map(TREAT_LABELS)
            sns.violinplot(
                data=plot_data, x="arm", y=lc, ax=ax,
                palette={TREAT_LABELS[0]: TREAT_COLORS[0],
                         TREAT_LABELS[1]: TREAT_COLORS[1]},
                inner="box", linewidth=0.8, alpha=0.75,
            )
            a = plot_data[plot_data["w"] == 0][lc]
            b = plot_data[plot_data["w"] == 1][lc]
            if len(a) > 3 and len(b) > 3:
                _, p_mw = stats.mannwhitneyu(a, b, alternative="two-sided")
                pstr = "p<0.01" if p_mw < 0.01 else f"p={p_mw:.2f}"
            else:
                pstr = ""
            ax.set_title(f"{LOG_SHORT.get(lc, lc)}\n{pstr}", fontsize=9, pad=4)
            ax.set_xlabel("")
            ax.set_ylabel("ln(pg/mL)", fontsize=8)
            ax.set_xticklabels(ax.get_xticklabels(), fontsize=7, rotation=15)
        for ax in axes_flat[len(log_v):]:
            ax.set_visible(False)
        plt.tight_layout()
        p = os.path.join(plot_dir, "07_violin_by_treatment.png")
        plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

    # ── 08: Spearman correlation heatmap (log scale) ──────────────────────────
    # Spearman used because even log-transformed biomarkers are not always
    # perfectly normal. Complements the Pearson heatmap in plot 06.
    log_avail3 = [v for v in LOG_MAP.values() if v in df.columns]
    spear_df   = df[log_avail3].dropna()
    if len(spear_df) > 10:
        spear_mat = spear_df.corr(method="spearman")
        slbls     = [LOG_SHORT.get(c, c) for c in log_avail3]
        mask      = np.triu(np.ones_like(spear_mat, dtype=bool), k=1)
        fig, ax   = plt.subplots(figsize=(9, 7))
        sns.heatmap(spear_mat, mask=mask, annot=True, fmt=".2f",
                    cmap="coolwarm", center=0, vmin=-1, vmax=1,
                    linewidths=0.5, linecolor="white",
                    xticklabels=slbls, yticklabels=slbls,
                    ax=ax, annot_kws={"size": 9})
        ax.set_title(f"Spearman Correlations — Log Biomarkers — {title_prefix}",
                     fontsize=10, fontweight="bold", pad=8)
        plt.xticks(fontsize=8, rotation=30, ha="right")
        plt.yticks(fontsize=8, rotation=0)
        plt.tight_layout()
        p = os.path.join(plot_dir, "08_correlations_spearman.png")
        plt.savefig(p, bbox_inches="tight"); plt.close(); saved(p)

        # save raw Spearman matrix as CSV
        spear_out         = spear_mat.copy()
        spear_out.index   = slbls
        spear_out.columns = slbls
        p_csv = os.path.join(cohort_dir, "spearman_correlations.csv")
        spear_out.to_csv(p_csv)
        saved(p_csv)

    # ── 09: Biomarker outlier boxplots (raw + log, horizontal) ───────────────
    # Each biomarker gets one row with raw on the left and log on the right.
    # Points are colour-coded: normal (faint), mild outlier >1.5×IQR (orange),
    # extreme outlier >3×IQR (dark red diamond).  Fence lines are drawn.
    
    def _iqr_masks(series):
        """Return (normal, mild, extreme) boolean masks for a Series."""
        s   = series.dropna()
        q1, q3 = s.quantile(0.25), s.quantile(0.75)
        iqr = q3 - q1
        lo15, hi15 = q1 - 1.5 * iqr, q3 + 1.5 * iqr
        lo30, hi30 = q1 - 3.0 * iqr, q3 + 3.0 * iqr
        normal  = (s >= lo15) & (s <= hi15)
        mild    = ~normal & (s >= lo30) & (s <= hi30)
        extreme = (s < lo30) | (s > hi30)
        return s, q1, q3, iqr, lo15, hi15, lo30, hi30, normal, mild, extreme

    avail_bio09 = [c for c in PLOT_BIOMARKER_COLS if c in df.columns]
    
    fig09 = plt.figure(figsize=(20, len(avail_bio09) * 3.0))
    fig09.suptitle(f"Biomarker Outlier Detection — {title_prefix}",
                   fontsize=12, fontweight="bold", y=1.002)
    outer09 = gridspec.GridSpec(len(avail_bio09), 1, figure=fig09, hspace=0.55)

    for i, raw_col in enumerate(avail_bio09):
        log_col  = LOG_MAP.get(raw_col)
        bio_lbl  = BIOMARKER_LABELS.get(raw_col, raw_col)
        inner09  = gridspec.GridSpecFromSubplotSpec(
            1, 2, subplot_spec=outer09[i], width_ratios=[1, 1], wspace=0.35)

        for j, (col, xlabel, col_color) in enumerate([
            (raw_col, "pg/mL",     color),
            (log_col, "ln(pg/mL)", "#55A868"),
        ]):
            if col is None or col not in df.columns:
                continue
            ax09 = fig09.add_subplot(inner09[j])
            s, q1, q3, iqr, lo15, hi15, lo30, hi30, nm, mild, ext = _iqr_masks(df[col])

            ax09.boxplot(s, vert=False, patch_artist=True, showfliers=False,
                         widths=0.45,
                         boxprops=dict(facecolor=col_color, alpha=0.5, linewidth=1),
                         medianprops=dict(color="black", linewidth=2),
                         whiskerprops=dict(linewidth=1.2),
                         capprops=dict(linewidth=1.5))

            rng = np.random.default_rng(i * 10 + j)
            yj  = rng.uniform(-0.18, 0.18, len(s))
            ax09.scatter(s[nm],   1 + yj[nm.values],   alpha=0.10, s=4,  color=col_color)
            ax09.scatter(s[mild], 1 + yj[mild.values], alpha=0.60, s=14, color=_FENCE_COLORS["mild"],
                         label=f">1.5×IQR: n={mild.sum()}")
            ax09.scatter(s[ext],  1 + yj[ext.values],  alpha=0.90, s=22, color=_FENCE_COLORS["extreme"],
                         marker="D", label=f">3×IQR:   n={ext.sum()}")

            for xv, lc, ls in [(lo15, _FENCE_COLORS["mild"],    "--"),
                                (hi15, _FENCE_COLORS["mild"],    "--"),
                                (lo30, _FENCE_COLORS["extreme"], ":"),
                                (hi30, _FENCE_COLORS["extreme"], ":")]:
                ax09.axvline(xv, color=lc, linestyle=ls, lw=0.9, alpha=0.7)

            sfx = "Raw" if j == 0 else "Log"
            ax09.set_title(f"{bio_lbl} — {sfx}", fontsize=9, fontweight="bold", pad=3)
            ax09.set_xlabel(xlabel, fontsize=8)
            ax09.set_yticks([])
            n_tot = len(s)
            info  = (f"n={n_tot:,}  median={s.median():.1f}\n"
                     f"IQR={iqr:.1f}  skew={s.skew():.2f}\n"
                     f"Mild:    {mild.sum()} ({100*mild.sum()/n_tot:.1f}%)\n"
                     f"Extreme: {ext.sum()}  ({100*ext.sum()/n_tot:.1f}%)")
            ax09.text(0.99, 0.97, info, transform=ax09.transAxes,
                      ha="right", va="top", fontsize=7,
                      bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                                edgecolor="#cccccc", alpha=0.9))
            if mild.sum() > 0 or ext.sum() > 0:
                ax09.legend(fontsize=6.5, loc="upper left",
                             framealpha=0.85, edgecolor="#cccccc")

    p = os.path.join(plot_dir, "09_biomarker_outliers.png")
    fig09.savefig(p, bbox_inches="tight", dpi=300); plt.close(fig09); saved(p)

    # ── 10: Clinical variable outlier boxplots ────────────────────────────────
    clin10  = [c for c in CLINICAL_CONT if c in df.columns]
    nc10    = 4
    nr10    = int(np.ceil(len(clin10) / nc10))
    fig10, axes10 = plt.subplots(nr10, nc10, figsize=(20, nr10 * 3.8))
    fig10.suptitle(f"Clinical Variable Outlier Detection — {title_prefix}",
                   fontsize=12, fontweight="bold", y=1.01)

    for idx, col in enumerate(clin10):
        ax10   = axes10.flat[idx]
        lbl    = CLINICAL_LABELS.get(col, col)
        n_miss = df[col].isna().sum()
        s, q1, q3, iqr, lo15, hi15, lo30, hi30, nm, mild, ext = _iqr_masks(df[col])

        ax10.boxplot(s, vert=False, patch_artist=True, showfliers=False,
                     widths=0.45,
                     boxprops=dict(facecolor=color, alpha=0.5, linewidth=1),
                     medianprops=dict(color="black", linewidth=2),
                     whiskerprops=dict(linewidth=1.2),
                     capprops=dict(linewidth=1.5))

        rng10 = np.random.default_rng(idx + 99)
        yj10  = rng10.uniform(-0.18, 0.18, len(s))
        ax10.scatter(s[nm],   1 + yj10[nm.values],   alpha=0.10, s=3,  color=color)
        ax10.scatter(s[mild], 1 + yj10[mild.values], alpha=0.60, s=12, color=_FENCE_COLORS["mild"])
        ax10.scatter(s[ext],  1 + yj10[ext.values],  alpha=0.90, s=20, color=_FENCE_COLORS["extreme"],
                     marker="D")

        for xv, lc, ls in [(lo15, _FENCE_COLORS["mild"],    "--"),
                            (hi15, _FENCE_COLORS["mild"],    "--"),
                            (lo30, _FENCE_COLORS["extreme"], ":"),
                            (hi30, _FENCE_COLORS["extreme"], ":")]:
            ax10.axvline(xv, color=lc, linestyle=ls, lw=0.9, alpha=0.6)

        ax10.set_title(lbl, fontsize=9, fontweight="bold", pad=3)
        ax10.set_yticks([]); ax10.set_xlabel("Value", fontsize=8)
        n_tot = len(s)
        info  = (f"n={n_tot:,}  miss={n_miss}\n"
                 f"med={s.median():.1f}  IQR={iqr:.1f}\n"
                 f"skew={s.skew():.2f}\n"
                 f"Mild:    {mild.sum()} ({100*mild.sum()/n_tot:.1f}%)\n"
                 f"Extreme: {ext.sum()}  ({100*ext.sum()/n_tot:.1f}%)")
        ax10.text(0.99, 0.97, info, transform=ax10.transAxes,
                  ha="right", va="top", fontsize=7,
                  bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                            edgecolor="#cccccc", alpha=0.9))

    for ax10 in axes10.flat[len(clin10):]:
        ax10.set_visible(False)
    plt.tight_layout()
    p = os.path.join(plot_dir, "10_clinical_outliers.png")
    plt.savefig(p, bbox_inches="tight", dpi=300); plt.close(); saved(p)

    # ── 11: Biomarker Q-Q plots (log scale) ──────────────────────────────────
    # Q-Q plots are the right tool for normality assessment at n>1000 where
    # formal tests (Shapiro-Wilk) will always reject.  Log-transformed only —
    # raw biomarkers are so skewed that a Q-Q plot adds no information.
    log_avail11 = [v for k, v in LOG_MAP.items() if k in avail_bio09 and v in df.columns]
    nc11 = 4; nr11 = int(np.ceil(len(log_avail11) / nc11))
    fig11, axes11 = plt.subplots(nr11, nc11, figsize=(18, nr11 * 4.2))
    fig11.suptitle(f"Q-Q Plots — Log-Transformed Biomarkers — {title_prefix}",
                   fontsize=12, fontweight="bold", y=1.01)

    for idx, lc in enumerate(log_avail11):
        ax11  = axes11.flat[idx] if hasattr(axes11, "flat") else axes11
        vals  = df[lc].dropna()
        lbl   = LOG_LABELS.get(lc, lc)
        (osm, osr), (slope11, intercept11, r11) = stats.probplot(vals, dist="norm")
        ax11.scatter(osm, osr, alpha=0.25, s=8, color="#55A868", zorder=2)
        xline = np.array([osm.min(), osm.max()])
        ax11.plot(xline, slope11 * xline + intercept11,
                  color="red", lw=1.5, zorder=3, label=f"r²={r11**2:.4f}")
        ax11.set_title(lbl, fontsize=9, fontweight="bold", pad=3)
        ax11.set_xlabel("Theoretical quantiles", fontsize=8)
        ax11.set_ylabel("Sample quantiles",      fontsize=8)
        sw_s, sw_p = stats.shapiro(vals if len(vals) <= 5000
                                   else vals.sample(5000, random_state=42))
        pstr = "<0.001" if sw_p < 0.001 else f"{sw_p:.3f}"
        skstr = f"skew={vals.skew():.2f}"
        ax11.text(0.03, 0.97, f"SW W={sw_s:.4f}  p={pstr}\n{skstr}",
                  transform=ax11.transAxes, ha="left", va="top", fontsize=7.5,
                  bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                            edgecolor="#cccccc", alpha=0.85))
        ax11.legend(fontsize=7.5, loc="lower right", framealpha=0.85)

    for ax11 in axes11.flat[len(log_avail11):]:
        ax11.set_visible(False)
    plt.tight_layout()
    p = os.path.join(plot_dir, "11_biomarker_qq.png")
    plt.savefig(p, bbox_inches="tight", dpi=300); plt.close(); saved(p)

    # ── 12: Clinical variable Q-Q plots ──────────────────────────────────────
    clin12 = [c for c in CLINICAL_CONT if c in df.columns]
    nc12   = 4; nr12 = int(np.ceil(len(clin12) / nc12))
    fig12, axes12 = plt.subplots(nr12, nc12, figsize=(18, nr12 * 4.0))
    fig12.suptitle(f"Q-Q Plots — Clinical Variables — {title_prefix}",
                   fontsize=12, fontweight="bold", y=1.01)

    for idx, col in enumerate(clin12):
        ax12  = axes12.flat[idx]
        vals  = df[col].dropna()
        lbl   = CLINICAL_LABELS.get(col, col)
        (osm, osr), (slope12, intercept12, r12) = stats.probplot(vals, dist="norm")
        ax12.scatter(osm, osr, alpha=0.25, s=8, color=color, zorder=2)
        xline = np.array([osm.min(), osm.max()])
        ax12.plot(xline, slope12 * xline + intercept12,
                  color="red", lw=1.5, zorder=3, label=f"r²={r12**2:.4f}")
        ax12.set_title(lbl, fontsize=9, fontweight="bold", pad=3)
        ax12.set_xlabel("Theoretical quantiles", fontsize=8)
        ax12.set_ylabel("Sample quantiles",      fontsize=8)
        sw_s, sw_p = stats.shapiro(vals if len(vals) <= 5000
                                   else vals.sample(5000, random_state=42))
        pstr = "<0.001" if sw_p < 0.001 else f"{sw_p:.3f}"
        ax12.text(0.03, 0.97,
                  f"SW W={sw_s:.4f}  p={pstr}\nskew={vals.skew():.2f}",
                  transform=ax12.transAxes, ha="left", va="top", fontsize=7.5,
                  bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                            edgecolor="#cccccc", alpha=0.85))
        ax12.legend(fontsize=7.5, loc="lower right", framealpha=0.85)

    for ax12 in axes12.flat[len(clin12):]:
        ax12.set_visible(False)
    plt.tight_layout()
    p = os.path.join(plot_dir, "12_clinical_qq.png")
    plt.savefig(p, bbox_inches="tight", dpi=300); plt.close(); saved(p)


# ==============================================================================
# 1. LOAD
# ==============================================================================
section("1. LOADING INPUT FILES")

csv_df = pd.read_csv(CSV_PATH)
csv_df = csv_df.drop(columns=["Unnamed: 0"], errors="ignore")
print(f"\n  Victor's CSV  : {csv_df.shape[0]:,} rows  x  {csv_df.shape[1]} cols")

xl_raw = pd.read_excel(XLSX_PATH, sheet_name="in")
xl_raw = xl_raw.replace("NA", np.nan)
for col in [c for c in xl_raw.columns if c not in ("id","visit","sample")]:
    xl_raw[col] = pd.to_numeric(xl_raw[col], errors="coerce")

print(f"  Pavan's XLSX  : {xl_raw.shape[0]:,} rows  x  {xl_raw.shape[1]} cols")
print(f"  Visit counts  : {xl_raw['visit'].value_counts().to_dict()}")

v1 = (xl_raw[xl_raw["visit"] == "V1"]
      .drop_duplicates(subset="id", keep="first")
      .drop(columns=["visit","sample"], errors="ignore")
      .reset_index(drop=True))
print(f"  V1 rows kept  : {len(v1):,}  unique IDs: {v1['id'].nunique():,}")


# ==============================================================================
# 2. TNFR CALIBRATION CHECK + COMPUTE LLOD IMPUTE VALUES
# ==============================================================================
section("2. TNFR CALIBRATION — EQUATION AND LIMITS")

both = xl_raw[xl_raw["tnfr_uplex"].notna() &
              xl_raw["tnfr_calibrated_rplex"].notna()].copy()
slope, intercept, r, _, _ = stats.linregress(
    both["tnfr_uplex"].values,
    both["tnfr_calibrated_rplex"].values)
r2            = r ** 2
zero_crossing = -intercept / slope

max_uplex      = xl_raw["tnfr_uplex"].max()
second_highest = xl_raw["tnfr_uplex"].nlargest(2).iloc[1]
ulod_cap_uplex = ASSAY_ULOD_UPLEX * DILUTION_FACTOR if ASSAY_ULOD_UPLEX else second_highest
ulod_cap_cal   = intercept + slope * ulod_cap_uplex

print(f"""
  Calibration equation (derived empirically, n={len(both):,} rows, all visits):
    tnfr_calibrated_rplex = {intercept:.4f} + {slope:.5f} × tnfr_uplex
    R² = {r2:.6f}  (= 1.0 — calibrated column is arithmetic transform of uplex)
    *** CONFIRM against Figure E2 in Kiernan supplement ***

  Zero-crossing: uplex < {zero_crossing:.1f} pg/mL → negative calibrated value
  Negative calibrated in all visits : {(xl_raw['tnfr_calibrated_rplex'] < 0).sum()}
  Negative calibrated in V1 only    : {(v1['tnfr_calibrated_rplex'] < 0).sum()}

  Above-ULOD in all visits : {(xl_raw['tnfr_uplex'] > ulod_cap_uplex).sum()}
  Above-ULOD in V1 only    : {(v1['tnfr_uplex'] > ulod_cap_uplex).sum()}
  ULOD cap (uplex)         : {ulod_cap_uplex:.1f} pg/mL  {"← second highest; update when Pavan confirms kit ULOD" if not ASSAY_ULOD_UPLEX else ""}
  ULOD cap (calibrated)    : {ulod_cap_cal:.1f} pg/mL

  V1 dilution check:
    V1 tnfr_calibrated median = {v1['tnfr_calibrated_rplex'].median():.1f} pg/mL
    Expected ~5,200–6,000 pg/mL (Kiernan Table 1: SP1=4,341, SP2=17,996)
    Appears already back-corrected ×{DILUTION_FACTOR} ✓  *** CONFIRM WITH PAVAN ***
""")

# Compute LLOD impute values for IL-1 and sRAGE from V1 minimum detected values
IL1_LLOD_IMPUTE   = v1["il1_pg_ml"].dropna().min()   if "il1_pg_ml"   in v1.columns else np.nan
SRAGE_LLOD_IMPUTE = v1["srage_pg_ml"].dropna().min() if "srage_pg_ml" in v1.columns else np.nan

print(f"  IL-1  min detected value (V1) : {IL1_LLOD_IMPUTE:.4f} pg/mL  ← LLOD impute value")
print(f"  sRAGE min detected value (V1) : {SRAGE_LLOD_IMPUTE:.4f} pg/mL  ← LLOD impute value")
print(f"  TNFR  LLOD impute value       : {TNFR_LLOD_IMPUTE:.4f} pg/mL  (C-0947 V1 lowest detected)")


# ==============================================================================
# 3. MERGE
# ==============================================================================
section("3. MERGING (Victor's CSV anchor, V1 biomarkers left-joined)")

merged = csv_df.merge(v1, on="id", how="left")
assert len(merged) == len(csv_df), "Row count changed — check for duplicate IDs"

has_any_bio = merged[ALL_BIOMARKER_COLS].notna().any(axis=1)
has_all_sp  = merged[Paper_MODEL_COLS].notna().all(axis=1)
has_cr      = merged["cr"].notna()

print(f"""
  Victor's CSV patients          : {len(csv_df):,}
  After merge                    : {len(merged):,}  (unchanged ✓)
  With ANY V1 biomarker          : {has_any_bio.sum():,}
  With all 3 SP biomarkers       : {has_all_sp.sum():,}
  With all 3 SP + creatinine     : {(has_all_sp & has_cr).sum():,}
  No V1 biomarkers at all (NaN)  : {(~has_any_bio).sum():,}
""")


# ==============================================================================
# 4. BUILD FOUR COHORTS
# ==============================================================================
section("4. BUILDING FOUR COHORTS")

# ── Cohort A: all 1,563, no changes ───────────────────────────────────────────
cohort_A = merged.copy()
cohort_A = add_log_transforms(cohort_A)

# ── Cohort B: V1 plasma present, raw, no imputation ───────────────────────────
cohort_B = merged[has_any_bio].copy().reset_index(drop=True)
cohort_B = add_log_transforms(cohort_B)

# ── Cohort C: Cohort B + full imputation + flag columns ───────────────────────
cohort_C = cohort_B.copy()

# Flag: 7 patients whose entire SP multiplexed panel failed
# These patients have KIM-1 but all of ang1/ang2/tnfr/il6/il1/strem1/srage = NaN
cohort_C["sp_panel_failed"] = (
    cohort_C[Paper_MODEL_COLS].isna().all(axis=1)
).astype(int)

# TNFR: flag and impute above-ULOD values (V2 issue — zero V1 rows affected)
cohort_C["tnfr_above_ulod"] = (cohort_C["tnfr_uplex"] > ulod_cap_uplex).astype(int)
cohort_C.loc[cohort_C["tnfr_above_ulod"] == 1,
             "tnfr_calibrated_rplex"] = ulod_cap_cal

# TNFR: flag and impute negative calibrated values (V2 issue — zero V1 rows affected)
cohort_C["tnfr_below_llod"] = (cohort_C["tnfr_calibrated_rplex"] < 0).astype(int)
cohort_C.loc[cohort_C["tnfr_below_llod"] == 1,
             "tnfr_calibrated_rplex"] = TNFR_LLOD_IMPUTE

# IL-1: flag and impute below-detection values
# NaN in IL-1 beyond the 7 panel-failure patients = LLOD (below detection)
# Only impute patients who do NOT have full panel failure
il1_below_detect = (cohort_C["il1_pg_ml"].isna() & (cohort_C["sp_panel_failed"] == 0))
cohort_C["il1_below_llod"] = il1_below_detect.astype(int)
cohort_C.loc[il1_below_detect, "il1_pg_ml"] = IL1_LLOD_IMPUTE

# sRAGE: flag and impute below-detection values (same logic as IL-1)
srage_below_detect = (cohort_C["srage_pg_ml"].isna() & (cohort_C["sp_panel_failed"] == 0))
cohort_C["srage_below_llod"] = srage_below_detect.astype(int)
cohort_C.loc[srage_below_detect, "srage_pg_ml"] = SRAGE_LLOD_IMPUTE

# Recompute log transforms after imputation
cohort_C = add_log_transforms(cohort_C)

# ── Cohort D: Cohort C filtered — drop 7 failed-panel patients + require cr ───
has_all_sp_C = cohort_C[Paper_MODEL_COLS].notna().all(axis=1)
has_cr_C     = cohort_C["cr"].notna()
cohort_D     = cohort_C[has_all_sp_C & has_cr_C].copy().reset_index(drop=True)

# Track exclusions
ids_A_not_B = sorted(set(cohort_A["id"]) - set(cohort_B["id"]))
ids_C_not_D = sorted(set(cohort_C["id"]) - set(cohort_D["id"]))

print(f"""
  Cohort A — all participants          : n = {len(cohort_A):,}
    Treatment R / L                    : {(cohort_A['w']==0).sum():,} / {(cohort_A['w']==1).sum():,}
    Deaths (inhosp90=1)                : {cohort_A['inhosp90'].sum():,}
    Without any V1 biomarker           : {(~has_any_bio).sum():,}

  Cohort B — V1 raw (no imputation)    : n = {len(cohort_B):,}
    Treatment R / L                    : {(cohort_B['w']==0).sum():,} / {(cohort_B['w']==1).sum():,}
    Deaths (inhosp90=1)                : {cohort_B['inhosp90'].sum():,}
    SP panel failed (flagged, kept)    : {(cohort_B[Paper_MODEL_COLS].isna().all(axis=1)).sum():,}

  Cohort C — V1 imputed                : n = {len(cohort_C):,}  (same patients as B)
    SP panel failure flagged           : {cohort_C['sp_panel_failed'].sum():,}  (kept, not dropped)
    TNFR above ULOD imputed            : {cohort_C['tnfr_above_ulod'].sum():,}  (V2 rows — 0 in V1)
    TNFR below LLOD imputed            : {cohort_C['tnfr_below_llod'].sum():,}  (V2 rows — 0 in V1)
    IL-1 below LLOD imputed            : {cohort_C['il1_below_llod'].sum():,}
    sRAGE below LLOD imputed           : {cohort_C['srage_below_llod'].sum():,}

  Cohort D — paper cohort              : n = {len(cohort_D):,}  (paper: 1,289)
    Treatment R / L                    : {(cohort_D['w']==0).sum():,} / {(cohort_D['w']==1).sum():,}
    Deaths (inhosp90=1)                : {cohort_D['inhosp90'].sum():,}
    Excluded vs C                      : {len(cohort_C) - len(cohort_D):,}  (7 panel failures + missing cr)
    Gap from paper n=1,289             : {len(cohort_D) - 1289:+,}  (likely cr definition difference)
""")


# ==============================================================================
# 5. MISSINGNESS DETAIL
# ==============================================================================
section("5. MISSINGNESS DETAIL")

sub("A → B: patients with no V1 plasma at all")
print(f"\n  Count: {len(ids_A_not_B):,}")
print(f"  Reason: not in Pavan's XLSX at Visit 1.")
print(f"  IDs (first 20): {ids_A_not_B[:20]}")
if len(ids_A_not_B) > 20:
    print(f"  ... and {len(ids_A_not_B)-20} more")

sub("7 patients: SP multiplexed panel failure (in B and C, dropped in D)")
partial = cohort_B[cohort_B[Paper_MODEL_COLS].isna().all(axis=1)]
print(f"\n  These patients have a V1 row in Pavan's XLSX but all SP panel")
print(f"  biomarkers (Ang-1, Ang-2, sTNFR-1, IL-6, IL-1, sTREM-1, sRAGE)")
print(f"  are NaN. KIM-1 is present — it runs on a separate assay.")
print("  " + partial[["id"] + Paper_MODEL_COLS + ["kim1_pg_ml"]].to_string(index=False))

sub("IL-1 below-detection (LLOD)  imputed in Cohort C")
n_il1 = cohort_C["il1_below_llod"].sum()
print(f"\n  Count: {n_il1} additional patients (beyond the 7 panel failures)")
print(f"  Reason: IL-1 values fell below assay detection limit.")
print(f"  Imputed to minimum detected value: {IL1_LLOD_IMPUTE:.4f} pg/mL")

sub("sRAGE below-detection (LLOD) — imputed in Cohort C")
n_srage = cohort_C["srage_below_llod"].sum()
print(f"\n  Count: {n_srage} additional patients (beyond the 7 panel failures)")
print(f"  Reason: sRAGE values fell below assay detection limit.")
print(f"  Imputed to minimum detected value: {SRAGE_LLOD_IMPUTE:.4f} pg/mL")

sub("C → D: excluded from paper cohort")
print(f"\n  Count: {len(ids_C_not_D):,}")
print(f"  Breakdown:")
n_panel = cohort_C.loc[cohort_C["id"].isin(ids_C_not_D), "sp_panel_failed"].sum()
n_cr    = len(ids_C_not_D) - n_panel
print(f"    SP panel failure (no SP biomarkers) : {n_panel}")
print(f"    Missing creatinine                  : {n_cr}")


for col in PLOT_BIOMARKER_COLS:
    if col not in cohort_B.columns: continue
    miss = cohort_B[col].isna().sum()
    pct  = 100 * miss / len(cohort_B)
    print(f"  {col:<32} {miss:>10,} {pct:>5.1f}%")
sub("Cohort B: clinical variable missingness")
print(f"\n  {'Column':<25} {'N missing':>10} {'%':>6}")
print(f"  {'-'*25} {'-'*10} {'-'*6}")
for col in sorted(cohort_B.columns, key=lambda c: -cohort_B[c].isna().sum()):
    if col in ("id", "inhosp90", "w") or col not in csv_df.columns:
        continue
    miss = cohort_B[col].isna().sum()
    if miss == 0:
        continue
    pct = 100 * miss / len(cohort_B)
    print(f"  {col:<25} {miss:>10,} {pct:>5.1f}%")

# ==============================================================================
# 6. DESCRIPTIVE STATISTICS
# ==============================================================================
section("6. DESCRIPTIVE STATISTICS")

for label, df, out_dir in [
    ("A_all_participants", cohort_A, DIR_A),
    ("B_v1_raw",           cohort_B, DIR_B),
    ("C_v1_imputed",       cohort_C, DIR_C),
    ("D_paper_cohort",     cohort_D, DIR_D),
]:
    st = describe_cohort(df, label)
    p  = os.path.join(out_dir, "descriptive_stats.csv")
    st.to_csv(p, index=False)
    saved(p)
    print(f"  {label}: {len(df):,} rows  →  descriptive_stats.csv")


# ==============================================================================
# 7. SAVE COHORT CSVs
# ==============================================================================
section("7. SAVING COHORT CSVs")

saves = [
    ("cohortA_all_participants.csv",  cohort_A, DIR_A),
    ("cohortB_v1_raw.csv",            cohort_B, DIR_B),
    ("cohortC_v1_imputed.csv",        cohort_C, DIR_C),
    ("cohortD_paper_cohort.csv",      cohort_D, DIR_D),
]
for fname, df, out_dir in saves:
    p = os.path.join(out_dir, fname)
    df.to_csv(p, index=False)
    print(f"  {fname:<42} {len(df):>6,} rows  x  {df.shape[1]} cols")
    saved(p)


# ==============================================================================
# 8. PLOTS PER COHORT
# ==============================================================================
section("8. GENERATING PLOTS FOR EACH COHORT (01–12)")

make_plots(cohort_A, "A", DIR_A, "Cohort A — All 1,563 Participants")
make_plots(cohort_B, "B", DIR_B, f"Cohort B — V1 Raw (n={len(cohort_B):,})")
make_plots(cohort_C, "C", DIR_C, f"Cohort C — V1 Imputed (n={len(cohort_C):,})")
make_plots(cohort_D, "D", DIR_D, f"Cohort D — Paper Cohort (n={len(cohort_D):,})")


# ==============================================================================
# 9. MISSINGNESS + CHARACTERISTICS TABLES (raw CSVs + Word docs)
# ==============================================================================
try:
    from clovers_tables import run_tables
    run_tables(cohort_A, cohort_B, cohort_C, cohort_D,
               OUTPUT_DIR, DIR_A, DIR_B, DIR_C, DIR_D)
except ImportError:
    print("\n  [SKIP] clovers_tables.py not found in scripts/ folder.")
    print("         Place it alongside this script and re-run to generate")
    print("         the formatted Word tables and structured CSV outputs.")


# ==============================================================================
# 10. FINAL SUMMARY
# ==============================================================================
section("Script complete :)")

print(f"""
  OUTPUT STRUCTURE  (all in outputs_clover_merge/)
  ─────────────────────────────────────────────────────────────
  cohortA_all_participants/
    cohortA_all_participants.csv     {len(cohort_A):>6,} rows
    descriptive_stats.csv
    missingness.csv                        ← from clovers_tables.py
    characteristics.csv                    ← from clovers_tables.py
    spearman_correlations.csv
    plots/ 01–12
      01  raw biomarker histograms
      02  log biomarker histograms
      03  clinical variable histograms
      04  missingness heatmap
      05  SP biomarker pairplot (log)
      06  Pearson correlation heatmap (log)
      07  violin plots by treatment arm
      08  Spearman correlation heatmap (log)
      09  biomarker outlier boxplots (raw + log)
      10  clinical variable outlier boxplots
      11  biomarker Q-Q plots (log)
      12  clinical variable Q-Q plots

  cohortB_v1_raw/                   {len(cohort_B):>6,} rows  (same patients as C)
  cohortC_v1_imputed/               {len(cohort_C):>6,} rows  (same patients as B, imputed)
  cohortD_paper_cohort/             {len(cohort_D):>6,} rows  (C minus 7 panel failures + missing cr)

  Root outputs (from clovers_tables.py):
    missingness_raw.csv
    characteristics_raw.csv
    etable1_missingness.docx
    etable2_characteristics.docx
    etable3_by_treatment.docx

EXCLUSION COUNTS
  ─────────────────────────────────────────────────────────────
  A → B  : {len(ids_A_not_B):,} patients — no V1 plasma at all (not in Pavan's XLSX)
  B = C  : same {len(cohort_B):,} patients — imputation only changes values, not rows
  C → D  : {len(ids_C_not_D):,} patients — 7 SP panel failures + {len(ids_C_not_D)-7} missing creatinine
  Gap from paper (n=1,289): {len(cohort_D) - 1289:+,} (likely cr definition difference)

  IMPUTATION APPLIED IN COHORT C
  ─────────────────────────────────────────────────────────────
  TNFR above ULOD capped : {cohort_C['tnfr_above_ulod'].sum()} row(s)  — C-0322 V2, not in V1
  TNFR below LLOD imputed: {cohort_C['tnfr_below_llod'].sum()} row(s)  — C-0088 V2, not in V1
  IL-1  below LLOD imputed: {cohort_C['il1_below_llod'].sum():,} row(s)  → {IL1_LLOD_IMPUTE:.4f} pg/mL
  sRAGE below LLOD imputed: {cohort_C['srage_below_llod'].sum():,} row(s)  → {SRAGE_LLOD_IMPUTE:.4f} pg/mL
  SP panel failure flagged: {cohort_C['sp_panel_failed'].sum()} row(s)  — kept in C, dropped in D

""")

runtime = time.time() - start_time

print(f"Runtime: {runtime:.1f} seconds")
print("[Script is done :)]")


