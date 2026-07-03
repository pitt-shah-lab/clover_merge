"""
clovers_tables.py
==================
Produces characteristics and missingness tables from whatever columns
exist in the merged cohorts. No hardcoded variable list.

Binary detection: any numeric column with exactly 2 unique non-null values
(0 and 1) is treated as binary. Everything else is continuous.

Columns always skipped: id, and any flag columns added during imputation.
"""

import os
import numpy as np
import pandas as pd
from scipy import stats
from docx import Document
from docx.shared import Pt, RGBColor, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_ALIGN_VERTICAL
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

SEP  = "=" * 70
SEP2 = "-" * 70
def section(t): print(f"\n{SEP}\n  {t}\n{SEP}")
def sub(t):     print(f"\n{SEP2}\n  {t}\n{SEP2}")

# Columns that should never appear in any table
ALWAYS_SKIP = {
    "id", "sp_panel_failed", "tnfr_above_ulod", "tnfr_below_llod",
    "il1_below_llod", "srage_below_llod",
}


def is_binary(series):
    """True if column has exactly 2 unique non-null values: 0 and 1."""
    vals = set(series.dropna().unique())
    return vals <= {0, 1, 0.0, 1.0} and len(vals) == 2


def get_columns(df):
    """Return list of (col, vtype) for every column in df to include."""
    result = []
    for col in df.columns:
        if col in ALWAYS_SKIP:
            continue
        if not pd.api.types.is_numeric_dtype(df[col]):
            continue
        vtype = "bin" if is_binary(df[col]) else "cont"
        result.append((col, vtype))
    return result


# ==============================================================================
# STAT HELPERS
# ==============================================================================

def median_iqr(series):
    s = series.dropna()
    if len(s) == 0:
        return "—"
    return f"{s.median():.1f} ({s.quantile(0.25):.1f}, {s.quantile(0.75):.1f})"

def n_pct(series, total):
    n = int((series == 1).sum())
    return f"{n} ({100*n/total:.1f}%)"

def miss_str(series, n):
    m = int(series.isna().sum())
    return f"{m} ({100*m/n:.1f}%)"

def p_continuous(s1, s2):
    a, b = s1.dropna(), s2.dropna()
    if len(a) < 3 or len(b) < 3:
        return "—"
    _, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    return "<0.01" if p < 0.01 else f"{p:.2f}"

def p_binary(s1, s2, n1, n2):
    c1 = int((s1 == 1).sum()); c2 = int((s2 == 1).sum())
    try:
        _, p, _, _ = stats.chi2_contingency(
            [[c1, n1-c1], [c2, n2-c2]], correction=False)
        return "<0.01" if p < 0.01 else f"{p:.2f}"
    except Exception:
        return "—"


# ==============================================================================
# DOCX HELPERS
# ==============================================================================

def _bg(cell, hex_color):
    tc = cell._tc; tcPr = tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear"); shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), hex_color); tcPr.append(shd)

def _borders(cell, color="CCCCCC", size=4):
    tc = cell._tc; tcPr = tc.get_or_add_tcPr()
    b = OxmlElement("w:tcBorders")
    for side in ("top", "bottom", "left", "right"):
        el = OxmlElement(f"w:{side}")
        el.set(qn("w:val"), "single"); el.set(qn("w:sz"), str(size))
        el.set(qn("w:color"), color); b.append(el)
    tcPr.append(b)

def _write(cell, text, bold=False, size=9,
           align=WD_ALIGN_PARAGRAPH.LEFT, color=None):
    cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    p = cell.paragraphs[0]; p.alignment = align
    p.paragraph_format.space_before = Pt(1)
    p.paragraph_format.space_after  = Pt(1)
    run = p.add_run(str(text))
    run.font.size = Pt(size); run.font.bold = bold; run.font.name = "Arial"
    if color:
        run.font.color.rgb = RGBColor.from_string(color)

def _header_row(tbl, headers, widths):
    row = tbl.add_row()
    for i, (h, w) in enumerate(zip(headers, widths)):
        c = row.cells[i]; c.width = Inches(w)
        _bg(c, "2E75B6"); _borders(c, "FFFFFF", 4)
        _write(c, h, bold=True, size=9,
               align=WD_ALIGN_PARAGRAPH.CENTER, color="FFFFFF")

def _data_row(tbl, values, widths, shade=False):
    row = tbl.add_row(); bg = "F5F7FB" if shade else "FFFFFF"
    for i, (v, w) in enumerate(zip(values, widths)):
        c = row.cells[i]; c.width = Inches(w)
        _bg(c, bg); _borders(c, "DDDDDD", 4)
        align = WD_ALIGN_PARAGRAPH.LEFT if i == 0 else WD_ALIGN_PARAGRAPH.CENTER
        _write(c, v, size=9, align=align)

def _new_doc(title):
    doc = Document()
    for s in doc.sections:
        s.top_margin = s.bottom_margin = Inches(1)
        s.left_margin = s.right_margin = Inches(1)
    p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    r = p.add_run(title)
    r.bold = True; r.font.size = Pt(11); r.font.name = "Arial"
    doc.add_paragraph()
    return doc

def _footnote(doc, text):
    doc.add_paragraph()
    p = doc.add_paragraph(); r = p.add_run(text)
    r.font.size = Pt(8); r.font.name = "Arial"; r.font.italic = True


# ==============================================================================
# TABLE BUILDERS
# ==============================================================================

def make_etable1(cohorts_dict, cols, out_path):
    """eTable 1 — missingness across all cohorts."""
    cnames = list(cohorts_dict.keys())
    headers = ["Variable"] + cnames
    var_w = 2.8; coh_w = round((7.5 - var_w) / len(cnames), 2)
    widths = [var_w] + [coh_w] * len(cnames)

    doc = _new_doc("eTable 1. Variable missingness across analytic cohorts.")
    tbl = doc.add_table(rows=0, cols=len(headers))
    tbl.style = "Table Grid"
    _header_row(tbl, headers, widths)

    for i, (col, vtype) in enumerate(cols):
        vals = [col]
        for cname, df in cohorts_dict.items():
            vals.append(miss_str(df[col], len(df)) if col in df.columns else "—")
        _data_row(tbl, vals, widths, shade=(i % 2 == 1))

    _footnote(doc,
        "Data show N (%) missing. "
        "Cohort A = all 1,563 participants; "
        "Cohort B = any V1 biomarker present (n≈1,340), no imputation; "
        "Cohort C = Cohort B with LLOD/ULOD imputation; "
        "Cohort D = paper cohort (SP biomarkers + creatinine, n≈1,316)."
    )
    doc.save(out_path)
    print(f"  → Saved: etable1_missingness.docx")


def make_etable2(cohorts_dict, cols, out_path):
    """eTable 2 — characteristics across all 4 cohorts."""
    cnames = list(cohorts_dict.keys())
    headers = ["Variable"] + \
              [f"{c}\n(n={len(df):,})" for c, df in cohorts_dict.items()]
    var_w = 2.8; coh_w = round((7.5 - var_w) / len(cnames), 2)
    widths = [var_w] + [coh_w] * len(cnames)

    doc = _new_doc("eTable 2. Baseline characteristics across analytic cohorts.")
    tbl = doc.add_table(rows=0, cols=len(headers))
    tbl.style = "Table Grid"
    _header_row(tbl, headers, widths)

    for i, (col, vtype) in enumerate(cols):
        vals = [col]
        for cname, df in cohorts_dict.items():
            if col not in df.columns:
                vals.append("—")
            elif vtype == "cont":
                vals.append(median_iqr(df[col]))
            else:
                vals.append(n_pct(df[col], len(df)))
        _data_row(tbl, vals, widths, shade=(i % 2 == 1))

    _footnote(doc,
        "Continuous: median (Q1, Q3). Binary: n (%). "
        "Biomarkers on raw untransformed scale."
    )
    doc.save(out_path)
    print(f"  → Saved: etable2_characteristics.docx")


def make_etable3(cohort_B, cols, out_path):
    """eTable 3: Cohort B by treatment arm with reported p-values."""
    lib = cohort_B[cohort_B["w"] == 1]
    res = cohort_B[cohort_B["w"] == 0]
    n_lib, n_res = len(lib), len(res)

    headers = [
        "Variable",
        f"Liberal Fluid\n(n={n_lib:,})",
        f"Restrictive Fluid\n(n={n_res:,})",
        "P-value",
    ]
    widths = [2.8, 1.7, 1.7, 0.8]

    doc = _new_doc(
        "eTable 3. Baseline characteristics of Cohort B by treatment arm."
    )
    tbl = doc.add_table(rows=0, cols=4)
    tbl.style = "Table Grid"
    _header_row(tbl, headers, widths)

    for i, (col, vtype) in enumerate(cols):
        if col == "w" or col not in cohort_B.columns:
            continue
        if vtype == "cont":
            sl = median_iqr(lib[col]); sr = median_iqr(res[col])
            pv = p_continuous(lib[col], res[col])
        else:
            sl = n_pct(lib[col], n_lib); sr = n_pct(res[col], n_res)
            pv = p_binary(lib[col], res[col], n_lib, n_res)
        _data_row(tbl, [col, sl, sr, pv], widths, shade=(i % 2 == 1))

    _footnote(doc,
        "Continuous: Mann-Whitney U. Binary: chi-squared. "
        "P-values not adjusted for multiple comparisons. "
        "w=0: Restrictive Fluid; w=1: Liberal Fluid."
    )
    doc.save(out_path)
    print(f"  → Saved: etable3_by_treatment.docx")


# ==============================================================================
# MAIN ENTRY POINT
# ==============================================================================

def run_tables(cohort_A, cohort_B, cohort_C, cohort_D,
               OUTPUT_DIR, DIR_A, DIR_B, DIR_C, DIR_D):

    section("9. MISSINGNESS + CHARACTERISTICS TABLES")

    cohorts = {
        "Cohort A": cohort_A,
        "Cohort B": cohort_B,
        "Cohort C": cohort_C,
        "Cohort D": cohort_D,
    }

    # Derive column list from Cohort A (has all columns pre-imputation)
    cols = get_columns(cohort_A)
    print(f"  {len(cols)} columns detected "
          f"({sum(1 for _,t in cols if t=='bin')} binary, "
          f"{sum(1 for _,t in cols if t=='cont')} continuous)")

    # ── Raw CSVs ──────────────────────────────────────────────────────────────
    sub("9A — Missingness CSV")
    miss_rows = []
    for col, vtype in cols:
        row = {"Column": col, "Type": vtype}
        for cname, df in cohorts.items():
            if col in df.columns:
                n_total   = len(df)
                n_missing = int(df[col].isna().sum())
                pct_miss  = round(100 * n_missing / n_total, 1)
            else:
                n_total = n_missing = pct_miss = None
            row[f"{cname}_N"]          = n_total
            row[f"{cname}_Missing"]    = n_missing
            row[f"{cname}_PctMissing"] = pct_miss
        miss_rows.append(row)
    miss_df = pd.DataFrame(miss_rows)
    miss_df.to_csv(os.path.join(OUTPUT_DIR, "missingness_raw.csv"), index=False)
    print(f"  → Saved: missingness_raw.csv  ({len(miss_df)} variables)")

    # Console summary: top 15 most-missing variables in Cohort B
    summary_col = "Cohort B_PctMissing"
    if summary_col in miss_df.columns:
        top_missing = (miss_df[["Column", "Cohort B_Missing", summary_col]]
                       .dropna()
                       .sort_values(summary_col, ascending=False)
                       .head(15))
        print(f"\n  Top missing variables in Cohort B:")
        print(f"  {'Column':<32} {'N Missing':>10} {'% Missing':>10}")
        print(f"  {'-'*32} {'-'*10} {'-'*10}")
        for _, r in top_missing.iterrows():
            if r[summary_col] > 0:
                print(f"  {r['Column']:<32} {int(r['Cohort B_Missing']):>10,} {r[summary_col]:>9.1f}%")

    for cname, df, out_dir in [
        ("Cohort A", cohort_A, DIR_A), ("Cohort B", cohort_B, DIR_B),
        ("Cohort C", cohort_C, DIR_C), ("Cohort D", cohort_D, DIR_D),
    ]:
        per_cohort_cols = ["Column", "Type",
                           f"{cname}_N", f"{cname}_Missing", f"{cname}_PctMissing"]
        miss_df[per_cohort_cols].rename(columns={
            f"{cname}_N":          "N_Total",
            f"{cname}_Missing":    "N_Missing",
            f"{cname}_PctMissing": "Pct_Missing",
        }).to_csv(os.path.join(out_dir, "missingness.csv"), index=False)

    sub("9B — Characteristics CSV")
    char_rows = []
    for col, vtype in cols:
        row = {"Column": col, "Type": vtype}
        for cname, df in cohorts.items():
            n = len(df)
            if col not in df.columns:
                row[f"{cname}_stat"] = "—"
            elif vtype == "cont":
                row[f"{cname}_stat"] = median_iqr(df[col])
            else:
                row[f"{cname}_stat"] = n_pct(df[col], n)
        char_rows.append(row)
    char_df = pd.DataFrame(char_rows)
    char_df.to_csv(os.path.join(OUTPUT_DIR, "characteristics_raw.csv"), index=False)
    print(f"  → Saved: characteristics_raw.csv")

    for cname, df, out_dir in [
        ("Cohort A", cohort_A, DIR_A), ("Cohort B", cohort_B, DIR_B),
        ("Cohort C", cohort_C, DIR_C), ("Cohort D", cohort_D, DIR_D),
    ]:
        char_df[["Column", "Type", f"{cname}_stat"]].rename(
            columns={f"{cname}_stat": "Stat"}
        ).to_csv(os.path.join(out_dir, "characteristics.csv"), index=False)

    print("  [clovers_tables.py is done :)]")

    # ── Word docs ─────────────────────────────────────────────────────────────
    sub("eTable 1: Missingness")
    make_etable1(cohorts, cols,
                 os.path.join(OUTPUT_DIR, "etable1_missingness.docx"))

    sub(" eTable 2: Characteristics")
    make_etable2(cohorts, cols,
                 os.path.join(OUTPUT_DIR, "etable2_characteristics.docx"))

    sub("eTable 3: Cohort B by treatment arm")
    make_etable3(cohort_B, cols,
                 os.path.join(OUTPUT_DIR, "etable3_by_treatment.docx"))

    print(f"\n  Processed {len(cols)} variables "
          f"({sum(1 for _,t in cols if t=='bin')} binary, "
          f"{sum(1 for _,t in cols if t=='cont')} continuous)")
   