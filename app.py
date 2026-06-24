"""
qPCR Data Analysis — Relative Expression

A Shiny for Python application that:
  1. Ingests a qPCR result CSV file.
  2. Computes mean Ct, combined housekeeping-gene (HKG) Ct, ΔCt, ΔΔCt and the
     relative expression 2^(-ΔΔCt). Its also possible to compute relative expression 
     values taking primer efficiency into account. (Primer Efficiency calculation is 
     not included and needs to be determined in advance.)
  3. Renders an interactive Plotly figure and exports tables (CSV) and the
     figure (high-resolution PNG via kaleido).

The whole analysis is wired as a chain of reactive.calc functions so that Shiny
only recomputes the steps whose direct inputs actually changed.
"""

# =============================================================================
# 1. IMPORTS & CONSTANTS
# =============================================================================
import re
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from shiny import reactive, req
from shiny.express import input, render, ui

# Okabe-Ito colour-blind-safe qualitative palette (default per-group colours).
OKABE_ITO = [
    "#E69F00", "#56B4E9", "#009E73", "#F0E442",
    "#0072B2", "#D55E00", "#CC79A7", "#000000",
]

# Default Plotly marker symbols cycled through per group.
MARKER_SYMBOLS = [
    "circle", "square", "diamond", "triangle-up",
    "triangle-down", "cross", "x", "star",
]

# Candidate keywords used to locate the relevant columns in arbitrary qPCR CSVs.
SAMPLE_KEYS = ["sample", "probe"]
GENE_KEYS = ["target", "gene", "detector", "assay"]
CT_KEYS = ["ct", "cq", "cp"]
# Optional column flagging well type; negative controls carry a "Neg." / "Negative" value.
PROPERTY_KEYS = ["property", "task", "content", "type"]


# =============================================================================
# 2. HELPER FUNCTIONS
# =============================================================================
def _find_column(columns, keywords, exclude=None):
    """Return the first column whose lower-cased name matches a keyword.

    Inputs:
        columns  : iterable of column names.
        keywords : ordered list of substrings to look for (priority order).
        exclude  : optional set of columns to ignore (already assigned).
    Output:
        The matched column name, or None.
    Design note: exact (stripped, lower-cased) equality is tried before a
    substring match so that e.g. a literal "Ct" column wins over "Detector"
    (which also contains the substring "ct").
    """
    exclude = exclude or set()
    cols = [c for c in columns if c not in exclude]
    lowered = {c: str(c).strip().lower() for c in cols}
    # Exact match first.
    for kw in keywords:
        for c in cols:
            if lowered[c] == kw:
                return c
    # Substring match second.
    for kw in keywords:
        for c in cols:
            if kw in lowered[c]:
                return c
    return None


def _locate_columns(df):
    """Locate (sample_id, gene, ct, property) columns in a parsed DataFrame.

    Returns a dict with keys 'sample', 'gene', 'ct', 'property'. 'property' is
    optional (None if absent); the others may also be None when unmatched.
    """
    sample = _find_column(df.columns, SAMPLE_KEYS)
    gene = _find_column(df.columns, GENE_KEYS, exclude={sample})
    ct = _find_column(df.columns, CT_KEYS, exclude={sample, gene})
    prop = _find_column(df.columns, PROPERTY_KEYS, exclude={sample, gene, ct})
    return {"sample": sample, "gene": gene, "ct": ct, "property": prop}


def coerce_ct(series, decimal):
    """Convert a Ct text column to float, honouring the decimal separator.

    Inputs:
        series  : pandas Series of raw (string) Ct values.
        decimal : "comma" or "period".
    Output:
        Float Series; un-parseable entries become NaN.
    Design note: when the decimal separator is a comma we simply swap "," for
    "." before coercion (qPCR exports do not use thousands separators for Ct).
    """
    s = series.astype(str).str.strip()
    if decimal == "comma":
        s = s.str.replace(",", ".", regex=False)
    return pd.to_numeric(s, errors="coerce")


def detect_csv_settings(path):
    """Auto-detect encoding, column separator and decimal separator for a CSV.

    Inputs:
        path : filesystem path to the uploaded CSV.
    Output:
        dict {"encoding", "sep", "decimal"} where 'sep' is one of the keys used
        by the separator selector ("auto"/"\\t"/","/";") and 'decimal' is
        "comma" or "period".
    Design notes:
        * Encoding defaults to latin1 because qPCR exports frequently contain
          the micro sign (µ); latin1 never raises on byte values.
        * The separator is inferred by counting candidate delimiters in the
          first non-empty line (pandas' sep=None sniffer is also used as a
          fallback to validate that the Ct column becomes detectable).
        * The decimal separator is inferred from whether the Ct column's values
          contain commas.
    """
    encoding = "latin1"
    # --- separator detection -------------------------------------------------
    sep = ","
    try:
        with open(path, encoding=encoding, errors="replace") as fh:
            first_line = ""
            for line in fh:
                if line.strip():
                    first_line = line
                    break
        counts = {"\t": first_line.count("\t"),
                  ";": first_line.count(";"),
                  ",": first_line.count(",")}
        best = max(counts, key=counts.get)
        sep = best if counts[best] > 0 else ","
    except Exception:
        sep = "auto"

    # --- decimal detection (needs the Ct column) -----------------------------
    decimal = "period"
    try:
        df = pd.read_csv(path, sep=None, engine="python", encoding=encoding,
                         dtype=str, keep_default_na=False, nrows=200)
        df.columns = [str(c).strip() for c in df.columns]
        cols = _locate_columns(df)
        if cols["ct"] is not None:
            ct_text = df[cols["ct"]].astype(str)
            has_comma = ct_text.str.contains(",").any()
            decimal = "comma" if has_comma else "period"
    except Exception:
        pass

    return {"encoding": encoding, "sep": sep, "decimal": decimal}


def parse_file(path, encoding, sep, decimal):
    """Read a CSV into a raw DataFrame using the given (or auto) settings.

    Inputs:
        path     : filesystem path.
        encoding : "Auto-detect" or a concrete codec name.
        sep      : "auto" or a literal separator character.
        decimal  : "comma"/"period" (unused here; applied later in coerce_ct so
                   the raw preview keeps the original text).
    Output:
        Raw DataFrame (all columns read as strings) or None on failure.
    """
    enc = "latin1" if encoding == "Auto-detect" else encoding
    sep_arg = None if sep == "auto" else sep
    try:
        df = pd.read_csv(path, sep=sep_arg, engine="python", encoding=enc,
                         dtype=str, keep_default_na=False)
    except Exception:
        return None
    df.columns = [str(c).strip() for c in df.columns]
    return df


def standardize(raw_df, decimal):
    """Reduce a raw qPCR DataFrame to [sample_id, gene, property, ct_value].

    Inputs:
        raw_df  : DataFrame returned by parse_file.
        decimal : decimal separator used for Ct coercion.
    Output:
        Standardised DataFrame, or None if required columns are missing.
        'property' is the raw well-type flag ("" when absent); negative
        controls carry a "Neg." / "Negative" value here, not in the Sample ID.
        'ct_value' is float (NaN where coercion failed).
    """
    if raw_df is None or raw_df.empty:
        return None
    cols = _locate_columns(raw_df)
    if not all(cols[k] for k in ("sample", "gene", "ct")):
        return None
    keep = [cols["sample"], cols["gene"], cols["ct"]]
    names = ["sample_id", "gene", "ct_raw"]
    if cols["property"]:
        keep.append(cols["property"])
        names.append("property")
    out = raw_df[keep].copy()
    out.columns = names
    out["sample_id"] = out["sample_id"].astype(str).str.strip()
    out["gene"] = out["gene"].astype(str).str.strip()
    if "property" in out.columns:
        out["property"] = out["property"].astype(str).str.strip()
    else:
        out["property"] = ""
    out["ct_value"] = coerce_ct(out["ct_raw"], decimal)
    return out


def parse_sample_id(sample_id):
    """Parse a Sample ID into (cell_line, timepoint_label, timepoint_h, exclude).

    Rule: split on whitespace; cell_line = first token, timepoint_label = last
    token, timepoint_h = first run of digits inside the label. A sample is
    flagged for exclusion when it is the negative control ("Neg.") or has only
    a single token (no usable cell-line/timepoint structure).

    Output:
        (cell_line:str, timepoint_label:str, timepoint_h:float|NaN, exclude:bool)
    """
    sid = str(sample_id).strip()
    tokens = sid.split()
    cell_line = tokens[0] if tokens else sid
    label = tokens[-1] if tokens else sid
    match = re.search(r"\d+", label)
    timepoint_h = float(match.group()) if match else np.nan
    exclude = (sid == "Neg.") or (len(tokens) <= 1)
    return cell_line, label, timepoint_h, exclude


def _group_list(raw_df):
    """Return the ordered unique (cell_line, dose) groups present in raw data.

    A stable sort guarantees that the per-group control indices used in the UI
    match the indices used when building the figure.
    """
    if raw_df is None or raw_df.empty:
        return []
    pairs = raw_df[["cell_line", "dose"]].drop_duplicates()
    pairs = pairs.sort_values(["cell_line", "dose"])
    return list(pairs.itertuples(index=False, name=None))


# =============================================================================
# 3. REACTIVE VALUES (stores)
# =============================================================================
# Per-file upload metadata + auto-detected defaults (list aligned to file order).
files_info = reactive.value([])

# The confirmed Sample-ID mapping (None until the user clicks "Confirm").
confirmed_mapping = reactive.value(None)

@reactive.effect
@reactive.event(input.files)
def _on_upload():
    """Capture uploaded files and pre-compute auto-detected parse settings.

    Resets any previously confirmed mapping so the verification step is redone
    for the new dataset.
    """
    fs = input.files()
    if not fs:
        files_info.set([])
        return
    infos = []
    for f in fs:
        stem = Path(f["name"]).stem
        detected = detect_csv_settings(f["datapath"])
        infos.append({"name": f["name"], "stem": stem,
                      "path": f["datapath"], **detected})
    files_info.set(infos)
    confirmed_mapping.set(None)


# =============================================================================
# 4. REACTIVE CALCULATIONS
#    calc_raw_ct -> calc_mean_ct -> calc_hkg_mean -> calc_delta_ct -> calc_ddct
# =============================================================================
@reactive.calc
def parsed_frames():
    """Parse every uploaded file with its current (per-file) settings.

    Reads the per-file encoding/decimal/separator inputs and the Re-parse
    button directly so that changing any of them invalidates this calc (and,
    transitively, everything downstream). Before the per-file inputs exist the
    input reads raise a silent exception that defers the computation — exactly
    the desired behaviour.

    Output:
        list aligned to files_info, each item:
            {"stem", "decimal", "raw": DataFrame|None, "std": DataFrame|None}
    """
    infos = files_info()
    if not infos:
        return []
    out = []
    for i, info in enumerate(infos):
        encoding = input[f"encoding_{i}"]()
        sep = input[f"sep_{i}"]()
        decimal = input[f"decimal_{i}"]()
        input[f"reparse_{i}"]()  # take a dependency on the Re-parse button
        raw = parse_file(info["path"], encoding, sep, decimal)
        std = standardize(raw, decimal)
        out.append({"stem": info["stem"], "decimal": decimal,
                    "raw": raw, "std": std})
    return out


@reactive.calc
def default_mapping():
    """Build the default Sample-ID -> metadata table from all parsed files.

    Output:
        DataFrame with columns
        ["Sample ID", "Cell Line", "Timepoint Label", "Timepoint (h)", "Exclude"].
    """
    frames = parsed_frames()
    # Negative controls are flagged in the "Property" column (e.g. "Negative"),
    # not in the Sample ID. Track, per Sample ID, whether any of its rows is so
    # flagged, so those samples are pre-selected for exclusion.
    sid_neg = {}
    for f in frames:
        if f["std"] is None:
            continue
        s = f["std"]
        for sid, prop in zip(s["sample_id"], s["property"]):
            is_neg = "neg" in str(prop).strip().lower()
            sid_neg[sid] = sid_neg.get(sid, False) or is_neg
    ids = sorted(sid_neg)
    rows = []
    for sid in ids:
        cell_line, label, tp_h, exclude = parse_sample_id(sid)
        rows.append({
            "Sample ID": sid,
            "Cell Line": cell_line,
            "Timepoint Label": label,
            "Timepoint (h)": tp_h,
            "Exclude": bool(exclude or sid_neg.get(sid, False)),
        })
    return pd.DataFrame(rows, columns=["Sample ID", "Cell Line",
                                       "Timepoint Label", "Timepoint (h)",
                                       "Exclude"])


@reactive.calc
def calc_raw_ct():
    """Merge all files into one long-format Ct table, applying the mapping.

    Depends on: parsed_frames, confirmed_mapping.
    Steps: concat standardised frames (adding 'dose' from the filename stem),
    join the confirmed Sample-ID mapping, drop excluded rows, drop NaN / zero
    Ct values.

    Output:
        DataFrame [dose, cell_line, timepoint_h, timepoint_label, gene, ct_value].
    """
    mapping = confirmed_mapping()
    req(mapping is not None)
    frames = parsed_frames()
    subs = []
    for f in frames:
        std = f["std"]
        if std is None:
            continue
        s = std[["sample_id", "gene", "ct_value"]].copy()
        s["dose"] = f["stem"]
        subs.append(s)
    req(len(subs) > 0)
    big = pd.concat(subs, ignore_index=True)

    # Normalise mapping dtypes (grid edits arrive as strings).
    m = mapping.copy()
    m["Timepoint (h)"] = pd.to_numeric(m["Timepoint (h)"], errors="coerce")
    m["Exclude"] = m["Exclude"].apply(
        lambda v: str(v).strip().lower() in ("true", "1", "yes"))
    m = m.rename(columns={
        "Sample ID": "sample_id",
        "Cell Line": "cell_line",
        "Timepoint Label": "timepoint_label",
        "Timepoint (h)": "timepoint_h",
        "Exclude": "exclude",
    })

    merged = big.merge(m, on="sample_id", how="left")
    merged = merged[~merged["exclude"].fillna(True)]
    merged = merged.dropna(subset=["ct_value", "timepoint_h"])
    merged = merged[merged["ct_value"] != 0]
    return merged[["dose", "cell_line", "timepoint_h",
                   "timepoint_label", "gene", "ct_value"]].reset_index(drop=True)


@reactive.calc
def _label_map():
    """Helper: map each numeric timepoint to its representative text label."""
    raw = calc_raw_ct()
    lm = raw.drop_duplicates("timepoint_h").set_index("timepoint_h")["timepoint_label"]
    return lm.to_dict()


@reactive.calc
def calc_mean_ct():
    """Mean Ct per (dose, cell_line, timepoint_h, gene).

    Depends on: calc_raw_ct, target_gene, hkg_genes (the latter two only matter
    downstream but are read so this table covers exactly the relevant genes).

    Output:
        DataFrame [dose, cell_line, timepoint_h, gene, mean_ct, n_replicates].
    """
    raw = calc_raw_ct()
    req(not raw.empty)
    grouped = (raw.groupby(["dose", "cell_line", "timepoint_h", "gene"])["ct_value"]
               .agg(mean_ct="mean", n_replicates="count")
               .reset_index())
    return grouped


@reactive.calc
def calc_hkg_mean():
    """Combined housekeeping-gene mean Ct per sample.

    Depends on: calc_raw_ct, hkg_genes.
    Takes every individual replicate row of every selected HKG and computes one
    arithmetic mean across them all per (dose, cell_line, timepoint_h).
    On the linear scale this arithmetic mean of Ct values corresponds to the
    geometric mean of expression — the Livak & Schmittgen (2001) reference
    normalisation.

    Output:
        DataFrame [dose, cell_line, timepoint_h, mean_ct_hkg].
    """
    raw = calc_raw_ct()
    req(not raw.empty)
    hkg = input.hkg_genes()
    req(hkg)
    sub = raw[raw["gene"].isin(hkg)]
    req(not sub.empty)
    h = (sub.groupby(["dose", "cell_line", "timepoint_h"])["ct_value"]
         .agg(mean_ct_hkg="mean")
         .reset_index())
    return h


@reactive.calc
def calc_delta_ct():
    """ΔCt = mean_ct(target) − mean_ct(HKG).

    Depends on: calc_mean_ct, calc_hkg_mean, target_gene.

    Output:
        DataFrame [dose, cell_line, timepoint_h, timepoint_label, delta_ct].
    """
    target = input.target_gene()
    req(target)
    mc = calc_mean_ct()
    t = mc[mc["gene"] == target]
    req(not t.empty)
    h = calc_hkg_mean()
    m = t.merge(h, on=["dose", "cell_line", "timepoint_h"], how="inner")
    m["delta_ct"] = m["mean_ct"] - m["mean_ct_hkg"]
    lm = _label_map()
    m["timepoint_label"] = m["timepoint_h"].map(lm)
    return m[["dose", "cell_line", "timepoint_h", "timepoint_label",
              "delta_ct"]].reset_index(drop=True)


@reactive.calc
def calc_ddct():
    """ΔΔCt and relative expression 2^(-ΔΔCt) relative to the reference timepoint.

    Depends on: calc_delta_ct, ref_timepoint.

    Output:
        DataFrame [dose, cell_line, timepoint_h, timepoint_label, ddct, rel_expr].
    """
    d = calc_delta_ct()
    req(not d.empty)
    ref = input.ref_timepoint()
    req(ref)
    ref_val = float(ref)
    ref_rows = (d[d["timepoint_h"] == ref_val]
                [["dose", "cell_line", "delta_ct"]]
                .rename(columns={"delta_ct": "delta_ct_ref"}))
    m = d.merge(ref_rows, on=["dose", "cell_line"], how="inner")
    m["ddct"] = m["delta_ct"] - m["delta_ct_ref"]
    m["rel_expr"] = 2.0 ** (-m["ddct"])
    m["rel_expr_pct"] = (m["rel_expr"] * 100).round(2)
    return m[["dose", "cell_line", "timepoint_h", "timepoint_label",
              "ddct", "rel_expr", "rel_expr_pct"]].reset_index(drop=True)


@reactive.calc
def calc_efficiency_intermediates():
    """Intermediate tables for the efficiency method (before ref-timepoint normalisation).

    Returns DataFrame [dose, cell_line, timepoint_h, timepoint_label,
                       tgt_q, ref_geomean, norm_ratio].
    - ref_geomean : geometric mean of Q(HKG) per sample
    - norm_ratio  : Q_target / ref_geomean, NOT yet divided by the reference timepoint
    """
    target = input.target_gene()
    req(target)
    hkg = input.hkg_genes()
    req(hkg)
    mc = calc_mean_ct()
    req(not mc.empty)

    all_genes = [target] + list(hkg)

    # Build efficiency map: {(gene, cell_line): E}
    cell_lines = mc["cell_line"].unique().tolist()
    eff_map = {}
    for gene in all_genes:
        for cl in cell_lines:
            key = f"eff_{re.sub(r'[^a-zA-Z0-9]', '_', gene)}_{re.sub(r'[^a-zA-Z0-9]', '_', cl)}"
            try:
                val = float(input[key]())
            except Exception:
                val = 1.0
            eff_map[(gene, cl)] = val

    # Quantities per gene per sample: Q = (1 + E)^(-Ct)
    rows = []
    for _, row in mc.iterrows():
        gene = row["gene"]
        cl = row["cell_line"]
        e = eff_map.get((gene, cl), 1.0)
        rows.append({
            "dose": row["dose"],
            "cell_line": cl,
            "timepoint_h": row["timepoint_h"],
            "gene": gene,
            "quantity": (1.0 + e) ** (-row["mean_ct"]),
            "n": row["n_replicates"],
        })
    qty = pd.DataFrame(rows)

    def geomean(x):
        return np.exp(np.mean(np.log(x.clip(lower=1e-30))))

    ref_norm = (qty[qty["gene"].isin(hkg)]
                .groupby(["dose", "cell_line", "timepoint_h"])
                .agg(ref_geomean=("quantity", geomean))
                .reset_index())

    tgt_qty = (qty[qty["gene"] == target]
               [["dose", "cell_line", "timepoint_h", "quantity"]]
               .rename(columns={"quantity": "tgt_q"}))

    m = tgt_qty.merge(ref_norm, on=["dose", "cell_line", "timepoint_h"], how="inner")
    m["norm_ratio"] = m["tgt_q"] / m["ref_geomean"]

    lm = _label_map()
    m["timepoint_label"] = m["timepoint_h"].map(lm)

    return m[["dose", "cell_line", "timepoint_h", "timepoint_label",
              "tgt_q", "ref_geomean", "norm_ratio"]].reset_index(drop=True)


@reactive.calc
def calc_efficiency_normalized():
    """Efficiency-corrected relative expression (Pfaffl / geometric mean method).

    Calls calc_efficiency_intermediates() and divides norm_ratio by its value at
    the reference timepoint to obtain rel_expr.

    Returns DataFrame [dose, cell_line, timepoint_h, timepoint_label, rel_expr].
    """
    inter = calc_efficiency_intermediates()
    req(not inter.empty)

    ref_tp = float(input.ref_timepoint())
    ref_rows = (inter[inter["timepoint_h"] == ref_tp]
                [["dose", "cell_line", "norm_ratio"]]
                .rename(columns={"norm_ratio": "ref_norm"}))
    m = inter.merge(ref_rows, on=["dose", "cell_line"], how="inner")
    m["rel_expr"] = m["norm_ratio"] / m["ref_norm"]
    m["rel_expr_pct"] = (m["rel_expr"] * 100).round(2)

    return m[["dose", "cell_line", "timepoint_h", "timepoint_label",
              "rel_expr", "rel_expr_pct"]].reset_index(drop=True)


@reactive.calc
def calc_replicate_rel():
    """Per-replicate relative expression for the optional data-point overlay.

    For each individual target replicate: ΔCt_rep = Ct_rep − mean_ct_hkg(group),
    ΔΔCt_rep = ΔCt_rep − ΔCt_ref(group), rel = 2^(-ΔΔCt_rep). The reference ΔCt
    is the (mean) reference-timepoint ΔCt of the same (dose, cell_line) group.

    Output:
        DataFrame [dose, cell_line, timepoint_h, rel_expr].
    """
    target = input.target_gene()
    req(target)
    raw = calc_raw_ct()
    t = raw[raw["gene"] == target].copy()
    req(not t.empty)
    h = calc_hkg_mean()
    t = t.merge(h[["dose", "cell_line", "timepoint_h", "mean_ct_hkg"]],
                on=["dose", "cell_line", "timepoint_h"], how="inner")
    t["delta"] = t["ct_value"] - t["mean_ct_hkg"]

    d = calc_delta_ct()
    ref = input.ref_timepoint()
    req(ref)
    ref_val = float(ref)
    ref_rows = (d[d["timepoint_h"] == ref_val]
                [["dose", "cell_line", "delta_ct"]]
                .rename(columns={"delta_ct": "delta_ref"}))
    t = t.merge(ref_rows, on=["dose", "cell_line"], how="inner")
    t["rel_expr"] = 2.0 ** (-(t["delta"] - t["delta_ref"]))
    t["rel_expr_pct"] = (t["rel_expr"] * 100).round(2)
    return t[["dose", "cell_line", "timepoint_h", "rel_expr_pct"]].reset_index(drop=True)


# =============================================================================
#    Reactive effects that populate the analysis-control choices
# =============================================================================
@reactive.effect
def _populate_target_and_axes():
    """Populate the target-gene, reference-timepoint, cell-line and dose inputs
    from the merged raw data once a mapping is confirmed."""
    mapping = confirmed_mapping()
    if mapping is None:
        return
    raw = calc_raw_ct()
    if raw.empty:
        return
    genes = sorted(raw["gene"].unique().tolist())
    current = input.target_gene()
    selected = current if current in genes else genes[0]
    ui.update_select("target_gene", choices=genes, selected=selected)

    timepoints = sorted(raw["timepoint_h"].unique().tolist())
    tp_choices = {str(t): _label_map().get(t, str(t)) for t in timepoints}
    cur_ref = input.ref_timepoint()
    ref_sel = cur_ref if cur_ref in tp_choices else str(timepoints[0])
    ui.update_select("ref_timepoint", choices=tp_choices, selected=ref_sel)

    cell_lines = sorted(raw["cell_line"].unique().tolist())
    ui.update_checkbox_group("cell_lines", choices=cell_lines, selected=cell_lines)

    doses = [f["stem"] for f in parsed_frames()]
    ui.update_checkbox_group("doses", choices=doses, selected=doses)


@reactive.effect
def _populate_hkg():
    """Refresh the housekeeping-gene choices whenever the target gene changes.

    Defaults to all detected genes except the currently selected target.
    """
    mapping = confirmed_mapping()
    if mapping is None:
        return
    raw = calc_raw_ct()
    if raw.empty:
        return
    genes = sorted(raw["gene"].unique().tolist())
    target = input.target_gene()
    hkg = [g for g in genes if g != target]
    ui.update_checkbox_group("hkg_genes", choices=hkg, selected=hkg)


# =============================================================================
#    Figure builder (shared by the live plot and the PNG export)
# =============================================================================
def _active_result():
    """Return the rel_expr table for whichever analysis method is selected."""
    try:
        method = input.analysis_method()
    except Exception:
        method = "ddct"
    if method == "efficiency":
        return calc_efficiency_normalized()
    return calc_ddct()


def build_figure():
    """Construct the Plotly figure from the active analysis result and the
    appearance inputs.

    Returns a plotly.graph_objects.Figure. Reads the per-group colour / marker /
    line-width inputs directly so that editing them updates both the on-screen
    plot and the exported PNG.
    """
    dd = _active_result()
    req(not dd.empty)

    active_cl = set(input.cell_lines())
    req(active_cl)  # wait until cell_lines are populated after mapping confirmation
    try:
        active_doses = set(input.doses()) or None
    except Exception:
        active_doses = None  # single-file case: no dose filter

    groups = _group_list(calc_raw_ct())
    show_points = input.show_points()
    try:
        connect_points = input.connect_points()
    except Exception:
        connect_points = False
    trace_mode = "lines+markers" if connect_points else "markers"
    msize = input.marker_size()
    try:
        method = input.analysis_method()
    except Exception:
        method = "ddct"
    rep = calc_replicate_rel() if (show_points and method == "ddct") else None

    fig = go.Figure()
    for idx, (cell_line, dose) in enumerate(groups):
        if cell_line not in active_cl:
            continue
        if active_doses is not None and dose not in active_doses:
            continue
        sub = dd[(dd["cell_line"] == cell_line) & (dd["dose"] == dose)]
        sub = sub.sort_values("timepoint_h")
        if sub.empty:
            continue

        try:
            color = input[f"color_{idx}"]()
        except Exception:
            color = OKABE_ITO[idx % len(OKABE_ITO)]
        try:
            symbol = input[f"marker_{idx}"]()
        except Exception:
            symbol = MARKER_SYMBOLS[idx % len(MARKER_SYMBOLS)]
        try:
            line_width = input[f"linewidth_{idx}"]()
        except Exception:
            line_width = 2.0
        try:
            name = input[f"label_{idx}"]()  or f"{cell_line} – {dose}"
        except Exception:
            name = f"{cell_line} – {dose}"

        fig.add_trace(go.Scatter(
            x=sub["timepoint_h"], y=sub["rel_expr_pct"],
            mode=trace_mode, name=name,
            line=dict(color=color, width=line_width),
            marker=dict(symbol=symbol, size=msize, color=color),
        ))

        if show_points and rep is not None:
            r = rep[(rep["cell_line"] == cell_line) & (rep["dose"] == dose)]
            if not r.empty:
                fig.add_trace(go.Scatter(
                    x=r["timepoint_h"], y=r["rel_expr_pct"], mode="markers",
                    name=name + " (replicates)", showlegend=False,
                    marker=dict(symbol=symbol, color=color,
                                size=max(4, msize - 3), opacity=0.4),
                ))

    if input.show_ref_line():
        fig.add_hline(y=100, line_dash="dash", line_color="gray")

    lm = _label_map()
    tickvals = sorted(dd["timepoint_h"].unique().tolist())
    ticktext = [lm.get(t, str(t)) for t in tickvals]

    try:
        show_ygrid = input.show_ygrid()
    except Exception:
        show_ygrid = True
    try:
        show_xgrid = input.show_xgrid()
    except Exception:
        show_xgrid = False

    yaxis = dict(title=input.yaxis_title(), ticks="outside",
                 showgrid=show_ygrid, gridcolor="rgba(0,0,0,0.1)")
    try:
        ymin = input.yaxis_min()
        ymax = input.yaxis_max()
        if ymin is not None or ymax is not None:
            yaxis["range"] = [ymin, ymax]
    except Exception:
        pass
    try:
        y_dtick = input.y_dtick()
        if y_dtick is not None and float(y_dtick) > 0:
            yaxis.update(tickmode="linear", tick0=0, dtick=float(y_dtick))
    except Exception:
        pass
    try:
        y_minor = input.y_minor_dtick()
        if y_minor is not None and float(y_minor) > 0:
            yaxis["minor"] = dict(dtick=float(y_minor), ticks="outside",
                                  showgrid=False)
    except Exception:
        pass

    xaxis = dict(title=input.xaxis_title(), ticks="outside",
                 showgrid=show_xgrid, gridcolor="rgba(0,0,0,0.1)",
                 tickmode="array", tickvals=tickvals, ticktext=ticktext)
    try:
        xmin = input.xaxis_min()
        xmax = input.xaxis_max()
        if xmin is not None or xmax is not None:
            xaxis["range"] = [xmin, xmax]
    except Exception:
        pass
    try:
        x_dtick = input.x_dtick()
        if x_dtick is not None and float(x_dtick) > 0:
            xaxis.update(tickmode="linear", tick0=0, dtick=float(x_dtick))
    except Exception:
        pass
    try:
        x_minor = input.x_minor_dtick()
        if x_minor is not None and float(x_minor) > 0:
            xaxis["minor"] = dict(dtick=float(x_minor), ticks="outside",
                                  showgrid=False)
    except Exception:
        pass

    fig.update_layout(
        template="plotly_white",
        title=input.plot_title(),
        height=500,
        xaxis=xaxis,
        yaxis=yaxis,
        legend=dict(title="Group"),
        margin=dict(l=60, r=20, t=60, b=60),
    )
    return fig


# =============================================================================
# 5. UI & RENDER FUNCTIONS (in app layout order)
# =============================================================================
ui.page_opts(title="qPCR Analysis — ΔΔCt & Efficiency-Corrected", fillable=False)

with ui.layout_columns(col_widths=[3, 9]):

    # -------------------------------------------------------------------------
    # LEFT COLUMN — controls (visible only after the mapping is confirmed)
    # -------------------------------------------------------------------------
    with ui.div(style=(
        "position: sticky;"
        "top: 0;"
        "max-height: 100vh;"
        "overflow-y: auto;"
        "padding-right: 6px;"
    )):
        ui.h4("Controls")

        @render.express
        def controls_ui():
            if confirmed_mapping() is None:
                return
            with ui.accordion(id="control_accordion", open=["Gene Selection",
                                                            "Analysis Settings"]):

                # --- Gene Selection ------------------------------------------
                with ui.accordion_panel("Gene Selection"):
                    ui.input_select("target_gene", "Target Gene", choices=[])
                    ui.input_checkbox_group("hkg_genes", "Housekeeping Genes",
                                            choices=[])

                # --- Analysis Settings ---------------------------------------
                with ui.accordion_panel("Analysis Settings"):
                    ui.input_radio_buttons(
                        "analysis_method",
                        "Analysis method",
                        choices={
                            "ddct": "ΔΔCt (Livak & Schmittgen)",
                            "efficiency": "Efficiency-corrected (Pfaffl)",
                        },
                        selected="ddct",
                    )
                    ui.input_select("ref_timepoint", "Reference Timepoint",
                                    choices=[])
                    ui.input_checkbox_group("cell_lines", "Cell Lines",
                                            choices=[])
                    if len(files_info()) > 1:
                        ui.input_checkbox_group("doses", "Doses / Conditions",
                                                choices=[])

                # --- Primer Efficiencies (only when efficiency method active) --
                with ui.accordion_panel("Primer Efficiencies"):
                    @render.express
                    def efficiency_inputs():
                        try:
                            method = input.analysis_method()
                        except Exception:
                            return
                        if method != "efficiency":
                            return
                        raw = calc_raw_ct()
                        if raw.empty:
                            return
                        target = input.target_gene()
                        hkg = list(input.hkg_genes())
                        all_genes = ([target] if target else []) + hkg
                        cell_lines = sorted(raw["cell_line"].unique().tolist())
                        if not all_genes or not cell_lines:
                            return
                        ui.markdown(
                            "Enter efficiency as a decimal "
                            "(e.g. `1.0` = 100 %, `0.95` = 95 %)."
                        )
                        for gene in all_genes:
                            ui.markdown(f"**{gene}**")
                            gene_key = re.sub(r"[^a-zA-Z0-9]", "_", gene)
                            for cl in cell_lines:
                                cl_key = re.sub(r"[^a-zA-Z0-9]", "_", cl)
                                ui.input_numeric(
                                    f"eff_{gene_key}_{cl_key}",
                                    f"{cl}",
                                    value=1.0,
                                    min=0.0,
                                    max=2.0,
                                    step=0.01,
                                )

                # --- Plot Appearance (collapsed by default) ------------------
                with ui.accordion_panel("Plot Appearance"):
                    ui.h6("Titles")
                    ui.input_text("plot_title", "Plot title",
                                  value="Relative mRNA Expression")
                    ui.input_text("xaxis_title", "X-axis label",
                                  value="Time after treatment (h)")
                    ui.input_text("yaxis_title", "Y-axis label",
                                  value="Relative mRNA Expression (%)")

                    ui.hr()
                    ui.h6("Per-group Color & Marker")

                    @render.express
                    def per_group_controls():
                        raw = calc_raw_ct()
                        if raw.empty:
                            return
                        for idx, (cell_line, dose) in enumerate(_group_list(raw)):
                            ui.markdown(f"**{cell_line} – {dose}**")
                            ui.input_text(
                                f"label_{idx}", "Label",
                                value=f"{cell_line} – {dose}")
                            ui.input_text(
                                f"color_{idx}", "Color",
                                value=OKABE_ITO[idx % len(OKABE_ITO)])
                            ui.input_select(
                                f"marker_{idx}", "Marker symbol",
                                choices=MARKER_SYMBOLS,
                                selected=MARKER_SYMBOLS[idx % len(MARKER_SYMBOLS)])
                            ui.input_numeric(
                                f"linewidth_{idx}", "Line width",
                                value=2, min=1, max=5, step=0.5)

                    ui.hr()
                    ui.h6("Global plot options")
                    ui.input_slider("marker_size", "Marker size",
                                    min=4, max=16, value=8)
                    ui.input_checkbox("connect_points",
                                      "Connect data points with lines",
                                      value=False)
                    ui.input_checkbox("show_points",
                                      "Overlay individual data points",
                                      value=False)
                    ui.input_checkbox("show_ref_line",
                                      "Show reference line at y = 100 %",
                                      value=True)

                    ui.hr()
                    ui.h6("Axis Ranges")
                    with ui.layout_columns(col_widths=[6, 6]):
                        ui.input_numeric("yaxis_min", "Y min (blank = auto)",
                                         value=None)
                        ui.input_numeric("yaxis_max", "Y max (blank = auto)",
                                         value=None)
                    with ui.layout_columns(col_widths=[6, 6]):
                        ui.input_numeric("xaxis_min", "X min (blank = auto)",
                                         value=None)
                        ui.input_numeric("xaxis_max", "X max (blank = auto)",
                                         value=None)

                    ui.hr()
                    ui.h6("Tick Marks")
                    ui.markdown("**Y-axis**")
                    with ui.layout_columns(col_widths=[6, 6]):
                        ui.input_numeric("y_dtick", "Major interval",
                                         value=None, min=0, step=10)
                        ui.input_numeric("y_minor_dtick", "Minor interval",
                                         value=None, min=0, step=5)
                    ui.markdown("**X-axis**")
                    with ui.layout_columns(col_widths=[6, 6]):
                        ui.input_numeric("x_dtick", "Major interval",
                                         value=None, min=0, step=1)
                        ui.input_numeric("x_minor_dtick", "Minor interval",
                                         value=None, min=0, step=1)

                    ui.hr()
                    ui.h6("Grid")
                    with ui.layout_columns(col_widths=[6, 6]):
                        ui.input_checkbox("show_ygrid", "Show Y grid",
                                          value=True)
                        ui.input_checkbox("show_xgrid", "Show X grid",
                                          value=False)

    # -------------------------------------------------------------------------
    # RIGHT COLUMN — main content
    # -------------------------------------------------------------------------
    with ui.div():

        # --- Panel 1: Upload & File Settings ---------------------------------
        with ui.card():
            ui.card_header("1 · Upload & File Settings")
            ui.input_file("files", "Upload CSV files", multiple=True,
                          accept=[".csv", ".CSV"])

            @render.express
            def file_settings_ui():
                """Per-file parse-settings accordion + 6-row preview table."""
                infos = files_info()
                if not infos:
                    ui.help_text("Upload one or more CSV files to begin. "
                                 "Each file's name (without extension) becomes "
                                 "its dose / condition label.")
                    return
                with ui.accordion(id="file_accordion"):
                    for i, info in enumerate(infos):
                        with ui.accordion_panel(info["name"]):
                            ui.input_select(
                                f"encoding_{i}", "Encoding",
                                choices=["Auto-detect", "latin1", "utf-8",
                                         "cp1252", "iso-8859-1"],
                                selected="Auto-detect")
                            ui.input_radio_buttons(
                                f"decimal_{i}", "Decimal separator",
                                choices={"comma": "Comma (,)",
                                         "period": "Period (.)"},
                                selected=info["decimal"])
                            ui.input_select(
                                f"sep_{i}", "Column separator",
                                choices={"auto": "Auto-detect", "\t": "Tab",
                                         ",": "Comma", ";": "Semicolon"},
                                selected=info["sep"])
                            ui.input_action_button(f"reparse_{i}", "Re-parse")

                            # Dynamic-id preview output (named before decoration
                            # so the express auto-registration gets a unique id).
                            def _make_preview(idx):
                                def preview():
                                    frames = parsed_frames()
                                    if idx >= len(frames):
                                        return render.DataGrid(pd.DataFrame())
                                    raw = frames[idx]["raw"]
                                    if raw is None:
                                        return render.DataGrid(
                                            pd.DataFrame({"error": [
                                                "Could not parse file."]}))
                                    return render.DataGrid(raw.head(6))
                                preview.__name__ = f"preview_{idx}"
                                return render.data_frame(preview)
                            _make_preview(i)

        # --- Panel 2: Sample ID Verification ---------------------------------
        with ui.card():
            ui.card_header("2 · Sample ID Verification")

            @render.express
            def verification_pre():
                frames = parsed_frames()
                if not any(f["std"] is not None for f in frames):
                    ui.help_text("The verification table appears once at least "
                                 "one file has been parsed successfully.")
                    return
                ui.markdown("Review the auto-parsed sample metadata below.")

            @render.data_frame
            def verify_grid():
                frames = parsed_frames()
                if not any(f["std"] is not None for f in frames):
                    return render.DataGrid(pd.DataFrame())
                data = default_mapping().drop(columns=["Exclude"])
                return render.DataGrid(data, width="100%")

            @render.express
            def verification_post():
                frames = parsed_frames()
                if not any(f["std"] is not None for f in frames):
                    return
                dm = default_mapping()
                all_ids = dm["Sample ID"].tolist()
                pre_excluded = dm[dm["Exclude"]]["Sample ID"].tolist()
                ui.hr()
                ui.strong("Exclude from analysis")
                ui.help_text(
                    "Negative controls (flagged in the Property column) and "
                    "single-token IDs are pre-selected.")

                # Negative controls are flagged in the Property column, often
                # with a blank/uninformative Sample ID. Collect the gene(s)
                # measured for each so the user can tell the controls apart.
                neg_genes = {}  # sid -> set of genes
                for f in frames:
                    if f["std"] is None:
                        continue
                    s = f["std"]
                    for sid, gene, prop in zip(
                            s["sample_id"], s["gene"], s["property"]):
                        if "neg" in str(prop).strip().lower():
                            neg_genes.setdefault(sid, set()).add(str(gene).strip())

                def _exclusion_label(sid):
                    base = sid.strip() if sid.strip() else "(blank / unnamed sample)"
                    if sid in neg_genes:
                        genes = ", ".join(sorted(g for g in neg_genes[sid] if g))
                        return (f"{base} — negative control ({genes})"
                                if genes else f"{base} — negative control")
                    return base

                choices = {sid: _exclusion_label(sid) for sid in all_ids}
                ui.input_checkbox_group(
                    "excluded_samples", None,
                    choices=choices, selected=pre_excluded)
                ui.input_action_button(
                    "confirm_mapping", "Confirm & proceed to analysis",
                    class_="btn-primary mt-2")

        # --- Panel 3: Plot ---------------------------------------------------
        with ui.card():
            ui.card_header("3 · Plot")

            @render.express
            def plot_help():
                if confirmed_mapping() is None:
                    ui.help_text("Confirm the Sample-ID mapping to generate the "
                                 "plot.")
                    return
                ui.input_select(
                    "png_scale", "PNG resolution (camera button)",
                    choices={"2": "2× — 2400×1200 px (screen)",
                             "3": "3× — 3600×1800 px (print 300 dpi)",
                             "4": "4× — 4800×2400 px (print 400 dpi)"},
                    selected="3")
            @render.ui
            def expression_plot():
                req(confirmed_mapping() is not None)
                fig = build_figure()
                try:
                    scale = int(input.png_scale())
                except Exception:
                    scale = 3
                config = {
                    "toImageButtonOptions": {
                        "format": "png",
                        "filename": "qpcr_plot",
                        "width": 1200,
                        "height": 600,
                        "scale": scale,
                    }
                }
                return ui.HTML(fig.to_html(full_html=False,
                                           include_plotlyjs="cdn",
                                           config=config))

        # --- Panel 4: Export -------------------------------------------------
        with ui.card():
            ui.card_header("4 · Export")

            @render.express
            def export_ui():
                if confirmed_mapping() is None:
                    ui.help_text("Export becomes available after analysis.")
                    return

                try:
                    _method = input.analysis_method()
                except Exception:
                    _method = "ddct"

                if _method == "efficiency":
                    ui.input_checkbox_group(
                        "export_tables", "Tables to include in CSV export",
                        choices={
                            "mean_ct": "Mean Ct per gene and sample",
                            "eff_ref_geomean": "Geometric mean of reference gene quantities — GeoMean(Q_HKG)",
                            "eff_norm_ratio": "Normalised ratio Q_target / GeoMean(Q_HKG) — before reference timepoint",
                            "rel_expr": "Efficiency-corrected relative expression",
                        },
                        selected=["mean_ct", "eff_ref_geomean", "eff_norm_ratio",
                                  "rel_expr"])
                else:
                    ui.input_checkbox_group(
                        "export_tables", "Tables to include in CSV export",
                        choices={
                            "mean_ct": "Mean Ct per gene and sample",
                            "hkg_mean": "Combined HKG mean Ct per sample",
                            "delta_ct": "ΔCt table",
                            "ddct": "ΔΔCt table",
                            "rel_expr": "Relative expression",
                        },
                        selected=["mean_ct", "hkg_mean", "delta_ct", "ddct",
                                  "rel_expr"])

                @render.download(filename="qpcr_results.csv")
                def download_csv():
                    """Concatenate the selected tables into one annotated CSV."""
                    target = input.target_gene()
                    selected = input.export_tables()
                    try:
                        method = input.analysis_method()
                    except Exception:
                        method = "ddct"

                    if method == "efficiency":
                        inter = calc_efficiency_intermediates()
                        specs = {
                            "mean_ct": ("Mean Ct per gene and sample",
                                        calc_mean_ct()),
                            "eff_ref_geomean": (
                                "Geometric mean of reference gene quantities GeoMean(Q_HKG)",
                                inter[["dose", "cell_line", "timepoint_h",
                                       "timepoint_label", "ref_geomean"]],
                            ),
                            "eff_norm_ratio": (
                                "Normalised ratio Q_target / GeoMean(Q_HKG) — before reference timepoint",
                                inter[["dose", "cell_line", "timepoint_h",
                                       "timepoint_label", "norm_ratio"]],
                            ),
                            "rel_expr": (
                                "Efficiency-corrected relative expression (%)",
                                calc_efficiency_normalized()[["dose", "cell_line",
                                                              "timepoint_h",
                                                              "timepoint_label",
                                                              "rel_expr_pct"]],
                            ),
                        }
                        key_order = ["mean_ct", "eff_ref_geomean",
                                     "eff_norm_ratio", "rel_expr"]
                    else:
                        specs = {
                            "mean_ct": ("Mean Ct per gene and sample",
                                        calc_mean_ct()),
                            "hkg_mean": ("Combined HKG mean Ct per sample",
                                         calc_hkg_mean()),
                            "delta_ct": ("Delta Ct table",
                                         calc_delta_ct()),
                            "ddct": ("Delta Delta Ct table",
                                     calc_ddct()[["dose", "cell_line",
                                                  "timepoint_h", "timepoint_label",
                                                  "ddct"]]),
                            "rel_expr": ("2^(-DDCt) relative expression (%)",
                                         calc_ddct()[["dose", "cell_line",
                                                      "timepoint_h", "timepoint_label",
                                                      "rel_expr_pct"]]),
                        }
                        key_order = ["mean_ct", "hkg_mean", "delta_ct",
                                     "ddct", "rel_expr"]
                    blocks = []
                    for key in key_order:
                        if key not in selected:
                            continue
                        name, table = specs[key]
                        if table.empty:
                            continue
                        header = f"## {name} — Target: {target}"
                        blocks.append(header + "\n" + table.to_csv(index=False))
                    yield "\n".join(blocks)


# =============================================================================
#    Mapping-confirmation effects & validation notifications
# =============================================================================
@reactive.effect
@reactive.event(input.confirm_mapping)
def _confirm_mapping():
    """Apply exclusion selections and lock the mapping into confirmed_mapping."""
    df = default_mapping().copy()
    try:
        excluded = list(input.excluded_samples())
    except Exception:
        excluded = []
    df["Exclude"] = df["Sample ID"].isin(excluded)
    confirmed_mapping.set(df)
    ui.notification_show("Mapping confirmed — analysis ready.",
                         type="message", duration=4)


@reactive.effect
def _warn_numeric_extraction():
    """Warn if any non-excluded Sample ID has no extractable numeric timepoint."""
    dm = default_mapping()
    if dm.empty:
        return
    bad = dm[(~dm["Exclude"]) & (dm["Timepoint (h)"].isna())]
    if not bad.empty:
        ids = ", ".join(bad["Sample ID"].head(8).tolist())
        ui.notification_show(
            f"Could not extract a numeric timepoint for: {ids}. "
            "These samples will be dropped from the analysis.",
            type="warning", duration=8)


@reactive.effect
def _warn_ct_coercion():
    """Warn (per file) if Ct values could not be coerced to float."""
    for i, f in enumerate(parsed_frames()):
        std = f["std"]
        if std is None:
            ui.notification_show(
                f"File '{f['stem']}': required Sample/Gene/Ct columns not found.",
                type="warning", duration=8)
            continue
        if len(std) and std["ct_value"].isna().all():
            ui.notification_show(
                f"File '{f['stem']}': Ct values could not be parsed — "
                "check the decimal separator.",
                type="warning", duration=8)


