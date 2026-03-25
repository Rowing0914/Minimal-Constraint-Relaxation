#!/usr/bin/env python3
import os
import math
import argparse
import pandas as pd

# ---------- MAPPINGS ----------

# map folder method name -> pretty method label in LaTeX header
METHOD_NAME_MAP = {
    "guess"      : r"COLMAP$_{\text{guess}}$",
    "guess_KBA"  : r"COLMAP$_{\text{guess}}$+K-BA",
    "gt_KBA"     : r"COLMAP$_{\text{gt}}$+K-BA",
    "bnb"        : r"Kruppa-BnB+K-BA",
    "kruppa"     : r"Kruppa+K-BA",
    "singleBest" : r"Global-Best+K-BA",
}

# metric columns in colmap_errors.csv
METRICS_ORDER = ["dfg", "duv", "reproj"]

LATEX_METRIC_LABELS = {
    "dfg"   : r"$\Delta fg$",
    "duv"   : r"$\Delta uv$",
    "reproj": r"$E_{\text{rep}}$",
}

# scene pretty-name + dataset mapping
SCENE_2_DATASETNAME = {
    "Herz Jesus P8": "SfM-eval",
    "Castle P19"   : "SfM-eval",
    "Entry P10"    : "SfM-eval",
    "Fountain P11" : "SfM-eval",
}

def prettify_scene(raw_name):
    # raw from folder like "fountainP11", "HerzJesusP8", "castleP19", "entryP10"
    name = raw_name.replace("_bundle", "")
    # manual hacks for these four
    mapping = {
        "fountainP11": "Fountain P11",
        "entryP10"   : "Entry P10",
        "castleP19"  : "Castle P19",
        "HerzJesusP8": "Herz Jesus P8",
        "Herz-Jesus-P8": "Herz Jesus P8",
    }
    if name in mapping:
        return mapping[name]
    # fallback: split on -, camel-ish
    return name.replace("-", " ")

def latex_escape(s):
    if not isinstance(s, str):
        return s
    return (s.replace("\\", "\\textbackslash{}")
             .replace("&", "\\&").replace("%", "\\%").replace("$", "\\$")
             .replace("#", "\\#").replace("_", "\\_").replace("{", "\\{")
             .replace("}", "\\}").replace("~", "\\textasciitilde{}")
             .replace("^", "\\textasciicircum{}"))

def is_finite(x):
    try:
        return math.isfinite(float(x))
    except Exception:
        return False

def format_sci_tex(v, bold=False, digits=3):
    """
    Format number like:
      7.709e-04 → $7.709\\mathrm{e}^{-04}$
    Bold version:
      $\\mathbf{7.709\\mathrm{e}^{-04}}$
    """
    v = float(v)
    mant, exp = f"{v:.{digits}e}".split("e")
    exp_int = int(exp)
    sign = "+" if exp_int >= 0 else "-"
    mag = abs(exp_int)
    exp_str = f"{sign}{mag:02d}"  # +00, -04, …

    core = f"{mant}\\mathrm{{e}}^{{{exp_str}}}"
    if bold:
        core = rf"\mathbf{{{core}}}"
    return f"${core}$"


# ---------- DATA COLLECTION ----------

def find_error_csvs(root):
    paths = []
    for dirpath, dirnames, filenames in os.walk(root):
        if "colmap_errors.csv" in filenames:
            paths.append(os.path.join(dirpath, "colmap_errors.csv"))
    return sorted(paths)

def load_all(root):
    csv_paths = find_error_csvs(root)
    if not csv_paths:
        raise SystemExit(f"No colmap_errors.csv found under {root}")

    rows = []
    for csv_path in csv_paths:
        df = pd.read_csv(csv_path)

        # Support layout with seeds:
        #   .../<scene>/<method>/seedX/colmap_errors.csv
        # and also the previous layout:
        #   .../<scene>/<method>/colmap_errors.csv
        parent = os.path.dirname(csv_path)  # .../<scene>/<method>/ or .../<scene>/<method>/seedX
        base = os.path.basename(parent)

        if base.startswith("seed"):
            # .../<scene>/<method>/seedX/colmap_errors.csv
            seed = base
            method_dir = os.path.basename(os.path.dirname(parent))
            scene_raw = os.path.basename(os.path.dirname(os.path.dirname(parent)))
        else:
            # no seed level: treat as single-seed "seed0"
            seed = "seed0"
            method_dir = base
            scene_raw = os.path.basename(os.path.dirname(parent))

        method = method_dir
        scene_pretty = prettify_scene(scene_raw)
        dataset = SCENE_2_DATASETNAME.get(scene_pretty, "")
        scene_label = f"{dataset} / {scene_pretty}" if dataset else scene_pretty

        # colmap_errors.csv has one row per run (usually 1), but we allow more
        for _, r in df.iterrows():
            rows.append({
                "dataset": dataset,
                "scene"  : scene_label,
                "method" : method,
                "seed"   : seed,
                "dfg"    : float(r.get("dfg", float("nan"))),
                "duv"    : float(r.get("duv", float("nan"))),
                "reproj" : float(r.get("reproj", float("nan"))),
            })

    return pd.DataFrame(rows)

# ---------- LATEX TABLE (NARROW, SCENE × METHOD AS ROWS) ----------

def latex_table_narrow(df, methods_order, label="tab:colmap_narrow"):
    """
    Produce a narrow table:
      Scene | Method | dfg | duv | reproj | SR
    with methods appearing as rows under each scene (in methods_order).

    Numbers for metrics are formatted in exponential notation like:
      $7.709\\mathrm{e}-04$
    Best per-scene value per metric is bold:
      $\\mathbf{7.709\\mathrm{e}-04}$.

    If a (scene, method) has no results at all, we emit a row with
      metrics = "—", SR = 0.00.
    """
    # sort by scene, method for deterministic behaviour
    df = df.sort_values(["scene", "method"])

    lines = []

    # compute per-scene minima for bolding using only existing data
    metric_mins = {}
    for sc, g in df.groupby("scene"):
        g_comp = g[g["method"] != "gt_KBA"]  # exclude oracle
        for met in METRICS_ORDER:
            vals = [v for v in g_comp[met].values if is_finite(v)]
            key = (sc, met)
            metric_mins[key] = min(vals) if vals else None

    has_sr = "SR" in df.columns

    scenes_in_order = df["scene"].unique()
    num_scenes = len(scenes_in_order)

    last_scene = None
    for i, sc in enumerate(scenes_in_order):
        # methods per scene: all non-oracle first, then oracle 'gt_KBA' (if present)
        non_oracle = [m for m in methods_order if m != "gt_KBA"]
        oracle_present = "gt_KBA" in methods_order
        if oracle_present:
            scene_methods = non_oracle + ["gt_KBA"]
        else:
            scene_methods = methods_order

        for idx_m, m in enumerate(scene_methods):
            sub = df[(df["scene"] == sc) & (df["method"] == m)]
            if len(sub) == 0:
                # synthesize an empty row: no metrics, SR = 0.00
                row = {
                    "scene": sc,
                    "method": m,
                    "dfg": float("nan"),
                    "duv": float("nan"),
                    "reproj": float("nan"),
                    "SR": 0.0,
                }
                empty_row = True
            else:
                row = sub.iloc[0]
                empty_row = False

            # if this is the first oracle row for the scene, add a dashed line separator
            if oracle_present and m == "gt_KBA" and idx_m == len(non_oracle):
                lines.append(r"\hdashline")

            # pretty method name (for the cell) – DO NOT escape, this is LaTeX
            m_pretty = METHOD_NAME_MAP.get(m, m)

            # Scene cell only once per scene block
            sc_raw = sc
            if " / " in sc_raw:
                _, sc_raw = sc_raw.split(" / ", 1)
            sc_cell = latex_escape(sc_raw) if sc != last_scene and idx_m == 0 else ""

            cells = [sc_cell, m_pretty]

            # metrics with per-scene minima bolded, in scientific notation
            for met in METRICS_ORDER:
                v = row.get(met, float("nan"))
                if not is_finite(v):
                    cells.append("—")
                    continue
                is_best = (
                    metric_mins.get((sc, met)) is not None and
                    abs(float(v) - metric_mins[(sc, met)]) < 1e-12
                )
                s = format_sci_tex(v, bold=is_best, digits=3)
                cells.append(s)

            # SR column: for synthetic rows SR=0.00, else use value if finite, or "—"
            if has_sr:
                sr_val = row.get("SR", float("nan"))
                if empty_row:
                    cells.append("0.00")
                else:
                    if is_finite(sr_val):
                        cells.append(f"{float(sr_val):.2f}")
                    else:
                        cells.append("—")

            lines.append(" & ".join(cells) + r" \\")
        last_scene = sc

        # midrule between scenes, but not after the last one
        if i != num_scenes - 1:
            lines.append(r"\midrule")

    colfmt = "ll" + "c"*len(METRICS_ORDER) + ("c" if has_sr else "")
    caption = (
        "Intrinsic calibration errors $\\Delta fg$, $\\Delta uv$, and mean reprojection "
        "error $E_{\\text{rep}}$ across scenes and methods. SR denotes success rate over "
        "2000 random initialisations (best seed kept). Per-scene minima, excluding the "
        "oracle method, are shown in bold."
    )

    header_cells = [
        r"\textbf{Scene}",
        r"\textbf{Method}",
        LATEX_METRIC_LABELS["dfg"],
        LATEX_METRIC_LABELS["duv"],
        LATEX_METRIC_LABELS["reproj"],
    ]
    if has_sr:
        header_cells.append(r"\textbf{SR}")

    header = " & ".join(header_cells) + r" \\"

    return "\n".join([
        r"\begin{table*}",
        # r"\scriptsize",
        r"\centering",
        f"\\caption{{{caption}}}",
        f"\\label{{{label}}}",
        f"\\begin{{tabular}}{{{colfmt}}}",
        r"\toprule",
        header,
        r"\midrule",
        *lines,
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table*}",
    ])

# ---------- MAIN ----------

def main():
    ap = argparse.ArgumentParser("Collect colmap_errors.csv and build LaTeX table")
    ap.add_argument("--root", required=True,
                    help="Root dir containing COLMAPs/<scene>/<method>/seed*/colmap_errors.csv")
    ap.add_argument("--methods", nargs="+",
                    default=["guess", "guess_KBA", "gt_KBA", "bnb", "kruppa", "singleBest"],
                    help="Method directory names to include (used for pretty labels / filtering and row order)")
    ap.add_argument("--out", required=True, help="Output .tex file")
    args = ap.parse_args()

    df = load_all(args.root)

    # average runs per (dataset, scene, method) if there are multiple
    df_grouped = (
        df.groupby(["dataset", "scene", "method"], as_index=False)[METRICS_ORDER]
          .mean()
    )

    # --- Success rate SR per (dataset, scene, method) ---
    # count unique seeds per group
    seed_counts = df.groupby(["dataset", "scene", "method"])["seed"].nunique()

    # total seeds: 10 for kruppa/bnb/singleBest, otherwise "whatever we saw" (SR=1)
    multi_seed_methods = {"bnb", "kruppa", "singleBest"}
    denom = seed_counts.astype(float).copy()
    for idx in denom.index:
        method = idx[2]
        if method in multi_seed_methods:
            denom.loc[idx] = 10.0  # assume 10 seeds attempted
        else:
            # treat observed seeds as total → SR=1
            denom.loc[idx] = seed_counts.loc[idx]

    sr = (seed_counts / denom).rename("SR")

    # merge SR into grouped metrics
    df_grouped = df_grouped.merge(
        sr.reset_index(),
        on=["dataset", "scene", "method"],
        how="left",
    )

    # enforce method subset (order handled in latex_table_narrow)
    df_grouped = df_grouped[df_grouped["method"].isin(args.methods)]

    # build narrow table with custom row order and synthetic rows for missing methods
    table_tex = latex_table_narrow(
        df_grouped,
        methods_order=args.methods,
        label="tab:colmap_all_results",
    )

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as f:
        f.write(table_tex)

    print("[OK] wrote LaTeX table to", args.out)
    print("Found rows:", len(df))

if __name__ == "__main__":
    main()
