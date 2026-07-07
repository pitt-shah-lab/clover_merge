"""
=============================================================
  # To run script, run commandline: python clover_5.12.26_init_analysis.py

  This is an initial analysis of the Clover dataset of biomarkers.
  CLOVER Biomarker Analysis Report.

  Objectives:
    - Look for Missing data
    - The upper and lower detection limits (LLOD/ULOD) for each assay
    - Basic IQR outlier detection
    - Basic distributions (raw vs log-transformed)
    - Who the multi-outlier patients are

  Notes from individuals providing data:
    - IL1 column (il1_pg_ml) is actually IL1RL1 (ST2), NOT IL-1b
    - sRAGE: n = 1330/1340 -- 10 samples blank because sub-aliquot plate was empty
    - Total cohort: 2,649 patient-visits

  Every lab assay has:
    - An LLOD (Lower Limit of Detection): the smallest concentration the machine
      can reliably measure.
    - A ULOD (Upper Limit of Detection): the highest concentration on the standard
      curve. We know the data value is high but not exactly how high.

  If a patient's IL-6 is 5,000 pg/mL but the ULOD is 2,00 
  i do not want to replace, cap, or impute anything. extremely high values could be really
  values from the sickest patients 

  LLOD/ULOD flags are DESCRIPTIVE:
    - below LLOD flag = this value may be imprecise 
    - above ULOD flag = this value is outside the standard 
    - neither flag removes or replaces the original value


  ── IQR calc and TUKEY OUTLIER ────────────────────────────────────────────────
  IQR = Interquartile Range = Q3 (75th percentile) minus Q1 (25th percentile).

  Tukey's 1.5xIQR rule:
    - Lower fence = Q1 - 1.5 * IQR
    - Upper fence = Q3 + 1.5 * IQR
    - Outside these fences = statistical outlier (flagged for review)

  LOG-TRANSFORM FIRST then apply Tukey:
- After log, distribution more symmetrical and fences give more precise info
    - log1p(x) = log(1 + x) handles zeros 

  GEOMETRIC MEAN  
  For log-normal data, the geometric mean (= exp of the mean of the log values)
  is central tendency measure 

"""

# ══════════════════════════════════════════════════════════════════════════════
# 1. PREPROCESSING
# ══════════════════════════════════════════════════════════════════════════════

# load libraries
import os
import warnings
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")   # non-interactive backend -- figures save without a display
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats
warnings.filterwarnings("ignore")

# ── data paths ────────────────────────────────────────────────────────────────
FILE_PATH  = "/Users/jaspreetsingh/Library/CloudStorage/OneDrive-UniversityofPittsburgh/Clover_Dataset/Clover.4.29.26.Editable.csv"
OUTPUT_DIR = "/Users/jaspreetsingh/Library/CloudStorage/OneDrive-UniversityofPittsburgh/Clover_Dataset/Clover_Outputs_5.12.26"

os.makedirs(OUTPUT_DIR, exist_ok=True)   # create output folder if it doesnt exist

#
rcParams.update({
    "font.family":       "DejaVu Sans",
    "font.size":         10,
    "axes.titlesize":    11,
    "axes.titleweight":  "bold",
    "axes.spines.top":   False,
    "axes.spines.right": False,
    "axes.edgecolor":    "#B8B0C2",
    "axes.linewidth":    0.8,
    "axes.grid":         True,
    "grid.color":        "#EDEAF0",
    "grid.linewidth":    0.6,
    "axes.axisbelow":    True,
    "figure.facecolor":  "white",
    "savefig.facecolor": "white",
    "savefig.dpi":       300,
    "savefig.bbox":      "tight",
})

C = {   # color palette
    "purple_deep":  "#5B3A87",
    "purple_main":  "#7E57C2",
    "purple_soft":  "#B39DDB",
    "purple_pale":  "#EDE7F6",
    "green_deep":   "#2E7D5B",
    "green_main":   "#5BAF85",
    "green_soft":   "#A8D5BA",
    "green_pale":   "#E6F2EB",
    "gray_dark":    "#4A4458",
    "gray_mid":     "#8B829C",
    "gray_light":   "#D9D4E0",
    "warn":         "#E8A33D",  
    "danger":       "#B85450",   
}

def soft_frame(ax):
    """Remove top/right spines and soften the remaining ones -- cleaner look."""
    for s in ("left", "bottom"):
        ax.spines[s].set_color(C["gray_light"])
        ax.spines[s].set_linewidth(0.8)


# ── biomarker column names ─────────────────────────────────────────────────────
# Within the dataset is the patients ID, visit, and sample
# visits are organized as V1, V2, etc.
# Note: il1_pg_ml = IL1RL1 / ST2 (sST2), NOT IL-1b -- confirmed by study team
BIOMARKERS = [
    "il1_pg_ml",              # IL1 is IL1RL1 (ST2) -- study team confirmed
    "ang1_pg_ml",
    "ang2_pg_ml",
    "tnfr_uplex",             # TNFR-1 calibrated uPlex
    "tnfr_calibrated_rplex",  # TNFR-1 calibrated rPlex
    "il6_pg_ml",
    "strem1_pg_ml",
    "kim1_pg_ml",
    "srage_pg_ml",            # sRAGE: expected n=1340, only 1330 present
                              # (10 blank due to empty sub-aliquot plate)
]

LABELS = {
    "il1_pg_ml":              "IL1RL1 / ST2 (pg/mL)",   # corrected from IL-1
    "ang1_pg_ml":             "Ang-1 (pg/mL)",
    "ang2_pg_ml":             "Ang-2 (pg/mL)",
    "tnfr_uplex":             "TNFR-1 uPlex (pg/mL)",
    "tnfr_calibrated_rplex":  "TNFR-1 Cal rPlex (pg/mL)",
    "il6_pg_ml":              "IL-6 (pg/mL)",
    "strem1_pg_ml":           "sTREM-1 (pg/mL)",
    "kim1_pg_ml":             "KIM-1 (pg/mL)",
    "srage_pg_ml":            "sRAGE (pg/mL)",
}

SHORT = {   # short axis labels for crowded plots
    "il1_pg_ml":              "ST2",
    "ang1_pg_ml":             "Ang-1",
    "ang2_pg_ml":             "Ang-2",
    "tnfr_uplex":             "TNFR-1\nuPlex",
    "tnfr_calibrated_rplex":  "TNFR-1\nCal-rPlex",
    "il6_pg_ml":              "IL-6",
    "strem1_pg_ml":           "sTREM-1",
    "kim1_pg_ml":             "KIM-1",
    "srage_pg_ml":            "sRAGE",
}

# ── LLOD / ULOD from Biomarker_LLOD_ULOD_2026_04_29.pdf ───────────────────────
# Source: README + Zoie's table (forwarded by Leila 2025-10-20)
# We do NOT replace, cap, or impute any values we only use the raw values are used as-is in all analyses but its good to understand this info
LLOD_ULOD = {
    "il1_pg_ml":              {"llod": 9.5,    "ulod": 25_000},
    "ang1_pg_ml":             {"llod": 17.0,   "ulod": 100_000},
    "ang2_pg_ml":             {"llod": 5.0,    "ulod": 10_000},
    "tnfr_uplex":             {"llod": 0.075,  "ulod": 1_000},
    "tnfr_calibrated_rplex":  {"llod": 0.075,  "ulod": 1_000},
    "il6_pg_ml":              {"llod": 0.165,  "ulod": 2_000},
    "strem1_pg_ml":           {"llod": 0.075,  "ulod": 3_000},
    "kim1_pg_ml":             {"llod": 0.125,  "ulod": 1_600},
    "srage_pg_ml":            {"llod": 0.13,   "ulod": 1_890},
}

# pandas treats all of these strings as missing when loading
MISSING_VALUES = ["NA", "N/A", "null", "None", ".", ""]


# ══════════════════════════════════════════════════════════════════════════════
# LOAD DATA

print("Loading data!")
df = pd.read_csv(FILE_PATH)

# replace every variant of "missing" with a real NA
df.replace(MISSING_VALUES, pd.NA, inplace=True)

# force all biomarker columns to numeric
# anything that cant be converted becomes NaN
for col in BIOMARKERS:
    if col in df.columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")

valid_bm = [b for b in BIOMARKERS if b in df.columns]
N_TOTAL  = len(df)

print(f"  Total rows in Dataset  : {N_TOTAL:,}")
print(f"  Columns in Dataset     : {df.shape[1]}")
print(f"  Biomarkers found       : {len(valid_bm)}")

# ── repeated-measures check ────────────────────────────────────────────────────
# Same patient appears multiple times (different visits) because later on a Standard t-tests / regression assume each row = different person

if "id" in df.columns:
    N_PATIENTS   = df["id"].nunique()
    visit_counts = df.groupby("id").size()
    print(f"  Unique patients        : {N_PATIENTS:,}")
    print(f"  Visits/patient (mean)  : {visit_counts.mean():.2f}")
    print(f"  Visits/patient (range) : {visit_counts.min()}--{visit_counts.max()}")
else:
    N_PATIENTS = None
    print("  WARNING: no 'id' column found -- can't count unique patients")


# ══════════════════════════════════════════════════════════════════════════════
# 2. MISSINGNESS!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
# ══════════════════════════════════════════════════════════════════════════════

print("\nStarting Missingness Analysis!")

# per-biomarker
col_missing = pd.DataFrame({
    "n_missing":   df[valid_bm].isna().sum(),
    "n_present":   df[valid_bm].notna().sum(),
    "pct_missing": df[valid_bm].isna().mean() * 100,
}).sort_values("pct_missing", ascending=True)

# per-patient-visit: what fraction of biomarkers are missing per row
row_miss_pct = df[valid_bm].isna().mean(axis=1) * 100

print(f"  Patients with ANY missing   : {(row_miss_pct > 0).sum():,}")
print(f"  Patients with >25% missing  : {(row_miss_pct > 25).sum():,}")
print(f"  Patients with >50% missing  : {(row_miss_pct > 50).sum():,}")


# ── Figure 1 : Missingness ─────────────────────────────────────────────────────
# fig = plt.figure(figsize=(12, 5.2))
# gs  = fig.add_gridspec(1, 2, width_ratios=[1.4, 1], wspace=0.45)

# # left panel: horizontal bar chart per biomarker, sorted by missingness
# ax1 = fig.add_subplot(gs[0])
# order = col_missing["pct_missing"].sort_values(ascending=True).index
# pct   = col_missing.loc[order, "pct_missing"]

# bars = ax1.barh([LABELS[c] for c in order], pct,
#                 color=C["purple_main"], height=0.7,
#                 edgecolor="white", linewidth=0.6)
# for bar, v in zip(bars, pct):
#     ax1.text(v + 0.4, bar.get_y() + bar.get_height()/2,
#              f"{v:.1f}%", va="center", fontsize=8, color=C["gray_dark"])

# # QC threshold lines: 25% = yellow flag, 50% = red flag
# ax1.axvline(25, color=C["warn"],   lw=1, linestyle="--", label="25% threshold")
# ax1.axvline(50, color=C["danger"], lw=1, linestyle="--", label="50% threshold")
# ax1.set_xlabel("% missing")
# ax1.set_title("A. Per-biomarker missingness", loc="left", color=C["purple_deep"])
# ax1.legend(loc="lower right", fontsize=8)
# ax1.set_xlim(0, max(pct.max() * 1.15, 5))
# soft_frame(ax1)

# # right panel: donut -- how many patients are partially vs fully missing
# ax2 = fig.add_subplot(gs[1])
# tiers = {
#     "0% missing": (row_miss_pct == 0).sum(),
#     "1-25%":      ((row_miss_pct > 0)  & (row_miss_pct <= 25)).sum(),
#     "26-50%":     ((row_miss_pct > 25) & (row_miss_pct <= 50)).sum(),
#     ">50%":       (row_miss_pct > 50).sum(),
# }
# wedge_colors = [C["green_main"], C["purple_soft"], C["warn"], C["danger"]]
# wedges, _, _ = ax2.pie(
#     tiers.values(), labels=None, colors=wedge_colors,
#     autopct=lambda p: f"{p:.1f}%" if p > 2 else "",
#     startangle=90, pctdistance=0.78,
#     wedgeprops={"edgecolor": "white", "linewidth": 2, "width": 0.42},
#     textprops={"fontsize": 9, "color": "white", "weight": "bold"},
# )
# ax2.set_title(f"B. Patient-level missingness (n={N_TOTAL:,})", loc="left",
#               color=C["purple_deep"])
# ax2.legend(wedges, [f"{k}  (n={v:,})" for k, v in tiers.items()],
#            loc="center left", bbox_to_anchor=(1.05, 0.5), fontsize=8)

# plt.suptitle("Figure 1 - Missingness overview",
#              fontsize=13, fontweight="bold", color=C["purple_deep"],
#              x=0.05, ha="left", y=1.02)
# fig.savefig(f"{OUTPUT_DIR}/fig1_missingness.png")
# plt.close(fig)
# print("  Saved fig1_missingness.png")


# ── Figure 1 : Biomarker Missingness ────────────────────────────────────────

print("\nGenerating Figure 1 (missingness) ...")

fig, ax = plt.subplots(figsize=(9.5, 5))

# sort low -> high missingness
order = (
    col_missing["pct_missing"]
    .sort_values(ascending=True)
    .index
)

pct = col_missing.loc[order, "pct_missing"]

labels = [
    LABELS[c]
    for c in order
]

# clean monochrome gradient
colors = plt.cm.magma(
    np.linspace(0.35, 0.75, len(pct))
)

bars = ax.barh(
    labels,
    pct,
    color=colors,
    edgecolor="none",
    height=0.72
)

# percentage labels
for bar, val in zip(bars, pct):

    ax.text(
        val + 0.6,
        bar.get_y() + bar.get_height()/2,
        f"{val:.1f}%",
        va="center",
        fontsize=8.5,
        color=C["gray_dark"]
    )

# only keep ONE important threshold
ax.axvline(
    25,
    color=C["danger"],
    linestyle="--",
    linewidth=1.2,
    alpha=0.8
)

ax.text(
    25.5,
    -0.7,
    "25% reference",
    fontsize=8,
    color=C["danger"]
)

# labels
ax.set_xlabel("% Missing", fontsize=10)

ax.set_title(
    "Per-biomarker missingness",
    fontsize=12,
    loc="left",
    color=C["purple_deep"]
)

# limits
ax.set_xlim(0, max(pct.max() * 1.15, 5))

# cleaner styling
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.grid(
    axis="x",
    alpha=0.15,
    linestyle=":"
)

plt.suptitle(
    "Figure 1 - Biomarker Missingness Overview",
    fontsize=13,
    fontweight="bold",
    color=C["purple_deep"],
    x=0.05,
    ha="left"
)

plt.tight_layout()

fig.savefig(
    f"{OUTPUT_DIR}/fig1_missingness.png",
    dpi=200,
    bbox_inches="tight"
)

plt.close(fig)

print("  Saved fig1_missingness.png")

# ══════════════════════════════════════════════════════════════════════════════
# 3. LLOD / ULOD  
# We flag values outside the assay  range 
# Nothing is replaced or removed

# PURPOSE:
#   - Identify biomarker measurements falling outside the assay's validated
#     quantitative detection range.
#   - Preserve all patient observations while documenting assay limitations.
#
# IMPORTANT:
#   - No observations are removed, capped, or imputed.
#   - Values below the LLOD or above the ULOD may still represent real biology,
#     especially in severe sepsis.
#   - These flags indicate potential assay quantification limitations rather
#     than erroneous or invalid patient data.
#
# DEFINITIONS:
#   LLOD = Lower Limit of Detection
#           Lowest concentration reliably distinguishable from background noise.
#
#   ULOD = Upper Limit of Detection
#           Highest concentration reliably quantifiable by the assay calibration
#           curve before saturation/nonlinearity occurs.
#

# ══════════════════════════════════════════════════════════════════════════════
print("\nLLOD / ULOD flagging (descriptive only, no imputation) ...")

lod_summary = {}
for col in valid_bm:
    llod = LLOD_ULOD[col]["llod"]
    ulod = LLOD_ULOD[col]["ulod"]

    below = (df[col] < llod) & df[col].notna()
    above = (df[col] > ulod) & df[col].notna()

    # flag columns only -- original values untouched
    df[col + "_below_llod"] = below
    df[col + "_above_ulod"] = above

    # log-transform directly from the raw column -- no imputation step
    # log1p(x) = log(1+x) handles zeros without blowing up
    df[col + "_log"] = np.log1p(df[col])

    lod_summary[col] = {
        "LLOD":           llod,
        "ULOD":           ulod,
        "n_below_llod":   below.sum(),
        "pct_below_llod": below.mean() * 100,
        "n_above_ulod":   above.sum(),
        "pct_above_ulod": above.mean() * 100,
    }

lod_df = pd.DataFrame(lod_summary).T


# ── Figure 2 LLOD/ULOD 
fig, ax = plt.subplots(figsize=(11, 5))
x = np.arange(len(valid_bm))
w = 0.38

below_vals = [lod_summary[c]["pct_below_llod"] for c in valid_bm]
above_vals = [lod_summary[c]["pct_above_ulod"] for c in valid_bm]

b1 = ax.bar(x - w/2, below_vals, w, color=C["purple_main"],
            label="Below LLOD", edgecolor="white", linewidth=0.5)
b2 = ax.bar(x + w/2, above_vals, w, color=C["green_main"],
            label="Above ULOD", edgecolor="white", linewidth=0.5)

for bars_grp in (b1, b2):
    for bar in bars_grp:
        h = bar.get_height()
        if h > 0.3:
            ax.text(bar.get_x() + bar.get_width()/2, h + 0.15, f"{h:.1f}",
                    ha="center", fontsize=7, color=C["gray_dark"])

ax.set_xticks(x)
ax.set_xticklabels([SHORT[c] for c in valid_bm], fontsize=9)
ax.set_ylabel("% of non-missing samples")
ax.set_title("Figure 2 - LLOD/ULOD",
             loc="left", fontsize=12, color=C["purple_deep"])
ax.legend(loc="upper right")
soft_frame(ax)

fig.savefig(f"{OUTPUT_DIR}/fig2_llod_ulod.png")
plt.close(fig)
print("  Saved fig2_llod_ulod.png")


# ══════════════════════════════════════════════════════════════════════════════
# 4. DISTRIBUTION CHECKS -- skewness, kurtosis, Shapiro-Wilk
# ══════════════════════════════════════════════════════════════════════════════

# Before running IQR or any stats we need to understand the shape of each distribution.
#
# Skewness: |skew| < 0.5 = roughly symmetric, 0.5-1.0 = moderate, > 1.0 = heavy
# Kurtosis: > 0 means heavier tails than Normal (more extreme values)
# Shapiro-Wilk: tests whether data is Normal -- capped at 5000 samples because
#   at large n it becomes hypersensitive and rejects everything for trivial reasons.
#   SW is a diagnostic here, not a final verdict.

print("\nDistribution checks (skewness, kurtosis, Shapiro-Wilk) ...")

def shapiro_safe(x):
    """Shapiro-Wilk on a capped sample -- avoids hypersensitivity at large n."""
    x = x.dropna()
    if len(x) < 3:
        return np.nan
    sample = x.sample(min(5000, len(x)), random_state=42)
    try:
        return stats.shapiro(sample).pvalue
    except Exception:
        return np.nan

dist_rows = []
for col in valid_bm:
    raw = df[col].dropna()
    log = df[col + "_log"].dropna()
    dist_rows.append({
        "biomarker":     col,
        "skew_raw":      raw.skew(),
        "skew_log":      log.skew(),
        "kurt_raw":      raw.kurt(),
        "kurt_log":      log.kurt(),
        "shapiro_p_raw": shapiro_safe(raw),
        "shapiro_p_log": shapiro_safe(log),
    })
dist_df = pd.DataFrame(dist_rows).set_index("biomarker")


# ══════════════════════════════════════════════════════════════════════════════
# 5. IQR OUTLIER DETECTION (on log scale, run on ALL biomarkers)
#
# Tukey's 1.5xIQR rule on log-transformed raw values.
# No biomarkers are skipped. No values are replaced before this step.
# Flagging is DESCRIPTIVE ONLY -- no observations are removed.
# High outliers in this cohort are likely the sickest patients and are
# scientifically important. They stay in all analyses.
# ══════════════════════════════════════════════════════════════════════════════

print("\nIQR outlier detection (log scale) ...")

iqr_summary = {}
for col in valid_bm:
    log_col = col + "_log"

    Q1  = df[log_col].quantile(0.25)
    Q3  = df[log_col].quantile(0.75)
    IQR = Q3 - Q1

    lower = Q1 - 1.5 * IQR
    upper = Q3 + 1.5 * IQR

    flag = (df[log_col] < lower) | (df[log_col] > upper)
    df[col + "_iqr_outlier"] = flag & df[col].notna()

    iqr_summary[col] = {
        "Q1_log":     Q1,
        "Q3_log":     Q3,
        "IQR_log":    IQR,
        "lower_log":  lower,
        "upper_log":  upper,
        "n_outliers":   int(df[col + "_iqr_outlier"].sum()),
        "pct_outliers": (flag & df[col].notna()).sum() / df[col].notna().sum() * 100,
    }

iqr_df = pd.DataFrame(iqr_summary).T

outlier_cols = [c + "_iqr_outlier" for c in valid_bm]


# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 3 -- Three sub-figures showing distributions
#   Fig 3  : Raw vs log histograms
#   Fig 3a : Violin plot
#   Fig 3b : Boxplots

# ── Figure 3 : Raw vs log histograms ──────────────────────────────────────────


print("\nGenerating Figure 3 (histograms) ...")

nrows = len(valid_bm)
fig, axes = plt.subplots(nrows, 2, figsize=(12, 2.3 * nrows))
fig.suptitle("Figure 3 - Raw (left) vs Log-transformed (right) distributions",
             fontsize=13, fontweight="bold", color=C["purple_deep"],
             x=0.05, ha="left", y=1.0)

for i, col in enumerate(valid_bm):
    label  = LABELS[col]
    raw    = df[col].dropna()
    log    = df[col + "_log"].dropna()
    sk_raw = dist_df.loc[col, "skew_raw"]
    sk_log = dist_df.loc[col, "skew_log"]

    # raw histogram
    a = axes[i, 0]
    a.hist(raw, bins=60, color=C["purple_main"], edgecolor="white",
           linewidth=0.3, alpha=0.92)
    a.axvline(LLOD_ULOD[col]["llod"], color=C["warn"],   lw=1.2,
              linestyle="--", label="LLOD")
    a.axvline(LLOD_ULOD[col]["ulod"], color=C["danger"], lw=1.2,
              linestyle="--", label="ULOD")
    a.set_title(f"{label} -- raw  (skew={sk_raw:.2f})", fontsize=9,
                loc="left", color=C["purple_deep"])
    a.set_ylabel("Count")
    a.legend(fontsize=7, loc="upper right")
    soft_frame(a)

    # log histogram with IQR fences -- runs on all biomarkers, no skipping
    b = axes[i, 1]
    b.hist(log, bins=60, color=C["green_main"], edgecolor="white",
           linewidth=0.3, alpha=0.92)
    b.axvline(iqr_summary[col]["lower_log"], color=C["purple_deep"],
              lw=1.2, linestyle="--", label="IQR low")
    b.axvline(iqr_summary[col]["upper_log"], color=C["danger"],
              lw=1.2, linestyle="--", label="IQR high")
    b.set_title(f"{label} -- log1p  (skew={sk_log:.2f}, "
                f"{iqr_summary[col]['pct_outliers']:.1f}% flagged)",
                fontsize=9, loc="left", color=C["green_deep"])
    b.legend(fontsize=7, loc="upper right")
    soft_frame(b)

plt.tight_layout()
fig.savefig(f"{OUTPUT_DIR}/fig3_distributions.png")
plt.close(fig)
print("  Saved fig3_distributions.png")


# ── Figure 3a : Violin plots (log scale) ──────────────────────────────────────
# Violins show the full shape of the distribution
# White bar = IQR (Q1 to Q3)
# White dot = median
# Dashed red lines = Tukey 1.5xIQR fences
# Green dots = values flagged as outliers (FLAGGED, NOT REMOVED)


print("\nGenerating Figure 3a (violin plots) ...")

fig, axes = plt.subplots(1, len(valid_bm),
                         figsize=(1.55 * len(valid_bm) + 2, 6.5), sharey=False)
if len(valid_bm) == 1:
    axes = [axes]

for i, col in enumerate(valid_bm):
    ax   = axes[i]
    data = df[col + "_log"].dropna()

    parts = ax.violinplot(data, positions=[0], showmedians=False,
                          showextrema=False, widths=0.85)
    for pc in parts["bodies"]:
        pc.set_facecolor(C["purple_soft"])
        pc.set_edgecolor(C["purple_deep"])
        pc.set_alpha(0.85)
        pc.set_linewidth(0.9)

    Q1, Q3 = iqr_summary[col]["Q1_log"], iqr_summary[col]["Q3_log"]
    lo, hi = iqr_summary[col]["lower_log"], iqr_summary[col]["upper_log"]
    med    = data.median()

    # always draw IQR bar, median, fences, and outlier dots
    ax.vlines(0, Q1, Q3, color="white", linewidth=8, zorder=3)   # IQR box
    ax.scatter(0, med, color="white", s=24, zorder=4,
               edgecolor=C["purple_deep"], linewidth=1)           # median dot
    ax.hlines([lo, hi], -0.18, 0.18, color=C["danger"],          # fences
              linewidth=1.2, linestyle="--", zorder=4)

    # flagged outliers -- NOT removed, just shown so we can see them
    # in this cohort these are likely the sickest patients
    outliers = data[(data < lo) | (data > hi)]
    if len(outliers):
        jitter = np.random.uniform(-0.07, 0.07, len(outliers))
        ax.scatter(jitter, outliers, color=C["green_deep"], s=10,
                   alpha=0.55, zorder=5, edgecolor="none")

    ax.set_title(SHORT[col], fontsize=10, color=C["purple_deep"])
    ax.set_xticks([])
    ax.set_xlim(-0.6, 0.6)
    if i == 0:
        ax.set_ylabel("log1p(value)")
    soft_frame(ax)

    ax.text(0.5, -0.06,
            f"{iqr_summary[col]['pct_outliers']:.1f}% flagged",
            transform=ax.transAxes, ha="center", fontsize=7,
            color=C["danger"])

plt.suptitle("Figure 3a - Violin plots (log scale)  "
             "white bar=IQR  dashed=fences  green dots=flagged (not removed)",
             fontsize=12, fontweight="bold", color=C["purple_deep"],
             x=0.05, ha="left", y=1.02)
plt.tight_layout()
fig.savefig(f"{OUTPUT_DIR}/fig3a_violins.png")
plt.close(fig)
print("  Saved fig3a_violins.png")



# # ── Figure 3b: Combined Boxplots (log scale) ───────────────────────────────

print("\nGenerating Figure 3b (combined boxplots) ...")

fig, ax = plt.subplots(figsize=(14, 6))

# collect all biomarker log data
plot_data = [
    df[col + "_log"].dropna()
    for col in valid_bm
]

# short labels
labels = [
    SHORT[col].replace("\n", " ")
    for col in valid_bm
]

# create boxplots

bp = ax.boxplot(
    plot_data,
    patch_artist=True,
    widths=0.55,
    medianprops=dict(color="white", linewidth=2),
    boxprops=dict(facecolor=C["purple_soft"], edgecolor=C["purple_deep"], linewidth=1.2),
    whiskerprops=dict(color=C["purple_deep"], linewidth=1.2, linestyle="--"),
    capprops=dict(color=C["purple_deep"], linewidth=1.4),
    flierprops=dict(marker="o", markerfacecolor=C["green_deep"], markeredgecolor="none", alpha=0.4, markersize=3)
)

# x-axis labels
ax.set_xticks(range(1, len(labels) + 1))

ax.set_xticklabels(
    labels,
    rotation=35,
    ha="right",
    fontsize=9
)

# axis labels
ax.set_ylabel("log1p(value)", fontsize=11)

# optional: add LLOD + ULOD markers
for i, col in enumerate(valid_bm, start=1):

    llod_log = np.log1p(LLOD_ULOD[col]["llod"])
    ulod_log = np.log1p(LLOD_ULOD[col]["ulod"])

    # little horizontal bars
    ax.plot(
        [i - 0.18, i + 0.18],
        [llod_log, llod_log],
        color="orange",
        linewidth=2
    )

    ax.plot(
        [i - 0.18, i + 0.18],
        [ulod_log, ulod_log],
        color="red",
        linewidth=2
    )

# title
plt.suptitle(
    "Figure 3b: Combined Biomarker Boxplots (log scale)",
    fontsize=13,
    fontweight="bold"
)

plt.tight_layout()

fig.savefig(
    f"{OUTPUT_DIR}/fig3b_combined_boxplots.png",
    dpi=150,
    bbox_inches="tight"
)

plt.close(fig)

print("  Saved fig3b_combined_boxplots.png")

# ══════════════════════════════════════════════════════════════════════════════
# DESCRIPTIVE STATISTICS + GEOMETRIC MEAN

def geomean_ci(x, alpha=0.05):
    """Geometric mean + 95% CI -- computed on log scale then back-transformed."""
    x = x.dropna()
    x = x[x > 0]
    if len(x) < 3:
        return (np.nan, np.nan, np.nan)
    log_x  = np.log(x)
    m, s, n = log_x.mean(), log_x.std(ddof=1), len(log_x)
    se     = s / np.sqrt(n)
    t_crit = stats.t.ppf(1 - alpha/2, n - 1)
    return (np.exp(m), np.exp(m - t_crit*se), np.exp(m + t_crit*se))

desc_rows = []
for col in valid_bm:
    raw = df[col].dropna()
    gm, gm_lo, gm_hi = geomean_ci(raw)
    desc_rows.append({
        "biomarker":    col,
        "n":            len(raw),
        "median":       raw.median(),
        "q1":           raw.quantile(0.25),
        "q3":           raw.quantile(0.75),
        "iqr":          raw.quantile(0.75) - raw.quantile(0.25),
        "min":          raw.min(),
        "max":          raw.max(),
        "mean_arith":   raw.mean(),       # arithmetic mean -- misleading for skewed data
        "geomean":      gm,               # geometric mean -- correct for log-normal
        "geomean_lo":   gm_lo,            # 95% CI lower
        "geomean_hi":   gm_hi,            # 95% CI upper
    })
desc_df = pd.DataFrame(desc_rows).set_index("biomarker")



# ══════════════════════════════════════════════════════════════════════════════
# SPEARMAN CORRELATION MATRIX
#
# Spearman rank correlation instead of Pearson because:
#   - Doesn't assume Normality
#   - Rank-based so extreme values don't distort it

print("\nSpearman correlations ...")
corr_df = df[valid_bm].corr(method="spearman")


# ── Figure 4 : Correlation heatmap ────────────────────────────────────────────
cmap_pg = LinearSegmentedColormap.from_list(
    "purple_green",
    [C["purple_deep"], C["purple_soft"], "#FFFFFF", C["green_soft"], C["green_deep"]],
)

fig, ax = plt.subplots(figsize=(8, 7))
short_names = [SHORT[c].replace("\n", " ") for c in valid_bm]
M = corr_df.values
im = ax.imshow(M, cmap=cmap_pg, vmin=-1, vmax=1, aspect="auto")
ax.set_xticks(range(len(short_names))); ax.set_xticklabels(short_names, rotation=40, ha="right")
ax.set_yticks(range(len(short_names))); ax.set_yticklabels(short_names)
for i in range(len(short_names)):
    for j in range(len(short_names)):
        v = M[i, j]
        ax.text(j, i, f"{v:.2f}", ha="center", va="center",
                fontsize=8, color="white" if abs(v) > 0.55 else C["gray_dark"])
plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04).set_label("Spearman rho", fontsize=9)
ax.set_title("Figure 4: Spearman rank-correlation matrix",
             fontsize=12, loc="left", color=C["purple_deep"])
fig.savefig(f"{OUTPUT_DIR}/fig4_correlation.png")
plt.close(fig)
print("  Saved fig4_correlation.png")



#. PER-VISIT BREAKDOWN

# Breaking down by visit helps spot timepoint-specific problems.
# Example:
#   - unusually high missingness at one visit may indicate workflow issues
#   - unusually high outlier burden may indicate biologic severity
#
# Heatmaps work well because color intensity reveals patterns immediately.

print("\nPer-visit breakdown ...")

if "visit" in df.columns:

    miss_v = (
        df.groupby("visit")[valid_bm]
        .apply(lambda g: g.isna().mean() * 100)
    )

    out_v = (
        df.groupby("visit")[outlier_cols]
        .mean() * 100
    )

    out_v.columns = valid_bm

    n_visits = miss_v.shape[0]

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(15, max(4, n_visits * 0.5 + 2))
    )

    short_names = [
        SHORT[c].replace("\n", " ")
        for c in valid_bm
    ]

    # ──────────────────────────────────────────────────────────────────
    # heatmap helper
    # ──────────────────────────────────────────────────────────────────

    def draw_heatmap(ax, data, title, cmap, fmt="{:.0f}%"):

        im = ax.imshow(
            data.values,
            aspect="auto",
            cmap=cmap,
            vmin=0
        )

        ax.set_xticks(range(len(short_names)))

        ax.set_xticklabels(
            short_names,
            rotation=40,
            ha="right"
        )

        ax.set_yticks(range(len(data.index)))
        ax.set_yticklabels(data.index)

        ax.set_title(
            title,
            fontsize=11,
            loc="left",
            color=C["purple_deep"]
        )

        plt.colorbar(im, ax=ax, fraction=0.04)

        thresh = (
            data.values.max() * 0.55
            if data.values.max()
            else 50
        )

        for r in range(data.shape[0]):
            for c in range(data.shape[1]):

                val = data.values[r, c]

                ax.text(
                    c,
                    r,
                    fmt.format(val),
                    ha="center",
                    va="center",
                    fontsize=7,
                    color="white" if val > thresh else C["gray_dark"]
                )

    # ──────────────────────────────────────────────────────────────────
    # draw heatmaps
    # ──────────────────────────────────────────────────────────────────

    draw_heatmap(
        axes[0],
        miss_v,
        "A. % missing by visit",
        "Wistia_r",
        "{:.0f}%"
    )

    draw_heatmap(
        axes[1],
        out_v,
        "B. % flagged outliers by visit",
        "pink_r",
        "{:.1f}%"
    )

    plt.suptitle(
        "Figure 5: Per-visit stratification",
        fontsize=13,
        fontweight="bold",
        color=C["purple_deep"],
        x=0.05,
        ha="left",
        y=1.02
    )

    plt.tight_layout()

    fig.savefig(
        f"{OUTPUT_DIR}/fig5_visit_heatmaps.png"
    )

    plt.close(fig)

    print("  Saved fig5_visit_heatmaps.png")

else:
    print("  'visit' column not found -- skipping per-visit heatmaps")

# ══════════════════════════════════════════════════════════════════════════════
# MULTI-OUTLIER PATIENT BURDEN
# ══════════════════════════════════════════════════════════════════════════════

# A patient flagged across many biomarkers at once is more interesting
# than one flagged in just one. Could mean:
#   - Genuinely critically ill (all markers elevated)
#   - Pre-analytical problem (haemolysis, wrong tube, dilution error, etc)
# Either way needs individual chart review. We NEVER exclude based on this alone.

print("\nMulti-outlier patient profile ...")

df["n_biomarkers_outlier"] = df[outlier_cols].sum(axis=1)
df["any_outlier"]          = df["n_biomarkers_outlier"] > 0

outlier_counts = (df["n_biomarkers_outlier"]
                  .value_counts().sort_index().reset_index())
outlier_counts.columns = ["n_biomarkers_outlier", "n_patients"]


# ── Figure 6 Multi-outlier burden ───────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(16, 6))
fig.suptitle("Figure 6: Multi-biomarker outlier burden per patient-visit",
             fontsize=14, fontweight="bold", color=C["purple_deep"])

# bar: how many patients have 0, 1, 2, 3... biomarkers flagged
axes[0].bar(outlier_counts["n_biomarkers_outlier"].astype(str),
            outlier_counts["n_patients"],
            color=C["green_main"], edgecolor="white")
axes[0].set_xlabel("Number of biomarkers flagged")
axes[0].set_ylabel("Number of patient-visits")
axes[0].set_title("Distribution of outlier burden", color=C["purple_deep"])
soft_frame(axes[0])
for x_val, y_val in zip(outlier_counts["n_biomarkers_outlier"],
                         outlier_counts["n_patients"]):
    axes[0].text(str(x_val), y_val + 1, f"{y_val:,}",
                 ha="center", fontsize=8, color=C["gray_dark"])

# heatmap: which biomarkers are flagged for the top 60 worst patients
# useful for seeing if the same patients are repeatedly problematic
top_patients = (
    df.nlargest(60, "n_biomarkers_outlier")[["id", "visit"] + outlier_cols]
    .set_index(["id", "visit"])
)
top_patients.columns = [c.replace("_iqr_outlier", "") for c in top_patients.columns]
top_patients.columns = [LABELS.get(c, c) for c in top_patients.columns]

im = axes[1].imshow(top_patients.values.astype(float), aspect="auto",
                    cmap="PuRd", vmin=0, vmax=1)
axes[1].set_xticks(range(top_patients.shape[1]))
axes[1].set_xticklabels(top_patients.columns, rotation=40, ha="right", fontsize=8)
axes[1].set_yticks(range(top_patients.shape[0]))
axes[1].set_yticklabels(
    [f"{idx[0]} v{idx[1]}" if isinstance(idx, tuple) else str(idx)
     for idx in top_patients.index],
    fontsize=6
)
axes[1].set_title("Top 60 most-flagged patient-visits  (purple = flagged)",
                  fontsize=9, color=C["purple_deep"])
plt.colorbar(im, ax=axes[1], fraction=0.03)

plt.tight_layout()
fig.savefig(f"{OUTPUT_DIR}/fig6_multi_outlier_patients.png")
plt.close(fig)
print("  Saved fig6_multi_outlier_patients.png")


# ══════════════════════════════════════════════════════════════════════════════
# SUMMARY TABLES
# 
# organize what im actually printing out
# geometric mean is the appropriate central tendency measure for log-normal data
# arithmetic mean reported too so you can see how different they are

print("\nWriting summary tables ...")

summary = desc_df.join(dist_df).join(iqr_df).join(col_missing)
summary.insert(0, "label", [LABELS[b] for b in summary.index])
summary["LLOD"]             = [LLOD_ULOD[b]["llod"] for b in summary.index]
summary["ULOD"]             = [LLOD_ULOD[b]["ulod"] for b in summary.index]
summary["pct_below_llod"]   = [df[c + "_below_llod"].mean() * 100 for c in summary.index]
summary["pct_above_ulod"]   = [df[c + "_above_ulod"].mean() * 100 for c in summary.index]

summary.to_csv(f"{OUTPUT_DIR}/biomarker_summary_table.csv")
print("  Saved biomarker_summary_table.csv")

# top / bottom 10 per biomarker -- are these being affected by a few super sick
# patients or a data collection error? check plate records before excluding
extreme_rows = []
for col in valid_bm:
    for direction, asc in [("HIGH", False), ("LOW", True)]:
        top = (df[["id", "visit", col]].dropna(subset=[col])
               .sort_values(col, ascending=asc).head(10).copy())
        top["biomarker"] = col
        top["direction"] = direction
        top["llod"]      = LLOD_ULOD[col]["llod"]
        top["ulod"]      = LLOD_ULOD[col]["ulod"]
        extreme_rows.append(top)

pd.concat(extreme_rows, ignore_index=True).to_csv(
    f"{OUTPUT_DIR}/extreme_patients.csv", index=False)
print("  Saved extreme_patients.csv")


# ══════════════════════════════════════════════════════════════════════════════
#  TERMINAL SUMMARY -- is everything done?
# ══════════════════════════════════════════════════════════════════════════════

print("\n" + "="*65)
print("  ANALYSIS COMPLETE :)")
print("="*65)
print(f"  Total patient-visits   : {N_TOTAL:,}")
if N_PATIENTS is not None:
    print(f"  Unique patients        : {N_PATIENTS:,}")
    print(f"  Visits/patient (mean)  : {visit_counts.mean():.2f}")
print(f"  Biomarkers analysed    : {len(valid_bm)}")

print("\n-- Missingness --")
print(col_missing[["n_missing", "pct_missing"]].to_string())

print("\n-- LLOD / ULOD Flags --")
print(lod_df[["LLOD", "ULOD", "n_below_llod", "pct_below_llod",
              "n_above_ulod", "pct_above_ulod"]].to_string())

print("\n-- IQR Outliers (log scale) --")
for col in valid_bm:
    s = iqr_summary[col]
    print(f"  {LABELS[col]:40s}: {s['n_outliers']:4d} flagged ({s['pct_outliers']:.1f}%)")

print("\n-- Geometric Mean vs Arithmetic Mean (raw scale) --")
print("  (geomean = correct for log-normal; arith mean is biased upward by outliers)")
for col in valid_bm:
    gm  = desc_df.loc[col, "geomean"]
    am  = desc_df.loc[col, "mean_arith"]
    med = desc_df.loc[col, "median"]
    print(f"  {LABELS[col]:40s}  median={med:>10.2f}  geomean={gm:>10.2f}  arith={am:>10.2f}")

print("\n-- Multi-Outlier Burden --")
print(f"  Patients with >=1 flagged biomarker  : {df['any_outlier'].sum():,} "
      f"({df['any_outlier'].mean()*100:.1f}%)")
print(f"  Patients with >=3 flagged biomarkers : "
      f"{(df['n_biomarkers_outlier'] >= 3).sum():,}")


print("\n-- Output Files :) --")
for fname in [
    "fig1_missingness.png",
    "fig2_llod_ulod.png",
    "fig3_distributions.png",
    "fig3a_violins.png",
    "fig3b_combined_boxplots.png",
    "fig4_correlation.png",
    "fig5_visit_heatmaps.png",
    "fig6_multi_outlier_patients.png",
    "biomarker_summary_table.csv",
    "extreme_patients.csv",
]:
    print(f"  {OUTPUT_DIR}/{fname}")

print("\nScript is done! :)")