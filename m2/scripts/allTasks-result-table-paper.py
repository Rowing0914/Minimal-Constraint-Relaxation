#!/usr/bin/env python3

import argparse
import pandas as pd
from io import StringIO

# =====================================
# Argument parser
# =====================================
def parse_args():
    p = argparse.ArgumentParser(description="Generate dim=0 task LaTeX table.")

    p.add_argument(
        "--input", "-i",
        type=str,
        default="../results/20250703-all-tasks/omega/all-tasks/full-raw.csv",
        help="Input raw full-tasks CSV (default: %(default)s)"
    )

    p.add_argument(
        "--andrea", "-a",
        type=str,
        default="andrea-tab1.csv",
        help="Andrea tab-1 CSV (default: %(default)s)"
    )

    p.add_argument(
        "--output", "-o",
        type=str,
        default="../results/dim0-task-stats.tex",
        help="Output LaTeX file (default: %(default)s)"
    )

    return p.parse_args()


# =====================================
# MAIN
# =====================================
def main():
    args = parse_args()

    # -----------------------------
    # Paths (now from argparse)
    # -----------------------------
    input_path  = args.input
    andrea_path = args.andrea
    out_tex     = args.output

    # -----------------------------
    # Load
    # -----------------------------
    df = pd.read_csv(input_path)
    df_andrea = pd.read_csv(andrea_path)

    # -----------------------------
    # Filter to systems with numeric sols
    # -----------------------------
    # df_dim0 = df[df["dim"] == 0].copy()
    df_dim0 = df[df["numSols"] > 0].copy()

    # -----------------------------
    # Stats per task at minimum views
    # -----------------------------
    def extract_min_views_stats_with_all_freq(group: pd.DataFrame) -> pd.Series:
        min_views = group["numViews"].min()
        filtered = group[group["numViews"] == min_views]
        filtered = filtered[filtered["numSols"].notna() & (filtered["numSols"] != -1)]

        min_count = filtered["numSols"].min()
        max_count = filtered["numSols"].max()
        min_count = int(min_count) if not pd.isna(min_count) else pd.NA
        max_count = int(max_count) if not pd.isna(max_count) else pd.NA
        min_count_freq = filtered[filtered["numSols"] == min_count]["frequency"].min()
        max_count_freq = filtered[filtered["numSols"] == max_count]["frequency"].max()

        return pd.Series({
            "task": group.name,
            "numVars": group["numVars"].iloc[0],
            "minViews": min_views,
            r"Min $|S_{N}|$": min_count,
            "minCountFreq": min_count_freq,
            r"Max $|S_{N}|$": max_count,
            "maxCountFreq": max_count_freq,
        })

    df_results = (
        df_dim0.groupby("task", group_keys=False)
               .apply(extract_min_views_stats_with_all_freq)
               .reset_index(drop=True)
    )

    # -----------------------------
    # Pretty column names
    # -----------------------------
    df_results.rename(columns={"task": "Task", "numVars": "Vars", "minViews": "Views"}, inplace=True)

    # -----------------------------
    # Pattern class mapping → ω_class
    # -----------------------------
    pattern_class_map = {
        "fguvs": "5-0", "fguv0": "5-0", "f1uvs": "5-0", "f1uv0": "5-0",
        "1guvs": "5-0", "1guv0": "5-0", "11uvs": "5-0", "11uv0": "5-0",
        "ffuvs": "5-0", "ffuv0": "5-0",
        "fgu0s": "4-0", "1gu0s": "4-0", "ffu0s": "4-0",
        "fg0vs": "4-1", "f10vs": "4-1", "1g0vs": "4-1", "110vs": "4-1", "ff0vs": "4-1",
        "fgu00": "3-0", "1gu00": "3-0", "ffu00": "3-0",
        "fg00s": "3-1", "1g00s": "3-1", "ff00s": "3-1",
        "fg0v0": "3-2", "f10v0": "3-2", "ff0v0": "3-2",
        "f1u0s": "3-3", "11u0s": "3-3",
        "fg000": "2-0",
        "f1u00": "2-1", "11u00": "2-1",
        "f100s": "2-2", "1100s": "2-2",
        "1g0v0": "2-3", "110v0": "2-3",
        "f1000": "1-0", "1g000": "1-0", "ff000": "1-0",
    }
    omega_col = r"$\omega_{\mathrm{class}}$"
    df_results[omega_col] = df_results["Task"].map(pattern_class_map)
    df_results[[omega_col, "omegaSubClass"]] = (
        df_results[omega_col].str.split("-", expand=True).fillna("9999").astype(int)
    )
    df_results = df_results.sort_values(by=["Vars", "omegaSubClass", "Views"]).reset_index(drop=True)
    df_results[omega_col] = df_results["omegaSubClass"]
    del df_results["omegaSubClass"]

    # -----------------------------
    # Merge Andrea's "M", Min/Max roots
    # -----------------------------
    andrea_min = df_andrea[
        ["Task", "M", "Min # sol. in C", "Max # sol. in C"]
    ].rename(columns={
        "M": "Andr",
        "Min # sol. in C": "Min-roots",
        "Max # sol. in C": "Max-roots",
    })

    df_results = df_results.merge(andrea_min, on="Task", how="left")
    df_results["Andr"] = df_results["Andr"].fillna("*")

    # -----------------------------
    # Select / order final columns
    # -----------------------------
    min_SN = r"Min $|S_{N}|$"
    max_SN = r"Max $|S_{N}|$"

    # Now include Min-roots / Max-roots
    final_cols = [
        "Task",
        "Vars",
        omega_col,
        "Views",
        "Andr",
        "Min-roots",
        "Max-roots",
        min_SN,
        max_SN,
    ]
    df_results = df_results[final_cols]

    # -----------------------------
    # Replace sentinel -1 with '*'
    # -----------------------------
    for c in ["Andr", "Min-roots", "Max-roots", min_SN, max_SN]:
        df_results[c] = df_results[c].replace(-1, "*")

    # -----------------------------
    # LaTeX writer
    # -----------------------------
    def _latex_fmt_cell(x):
        if pd.isna(x):
            return r"--"
        try:
            if isinstance(x, float) and x.is_integer():
                return str(int(x))
        except Exception:
            pass
        return str(x)

    def dataframe_to_latex_grouped(
        df: pd.DataFrame,
        caption: str,
        label: str,
        colspec: str = None,
        center: bool = True,
        use_booktabs: bool = True,
        primary: str = "Vars",
        secondary: str = omega_col,
        midrule_cmd: str = r"\midrule",
        dash_cmd: str = r"\hdashline"
    ):
        cols = list(df.columns)
        # 9 columns → l + 8c = "lcccccccc"
        colspec = colspec or ("l" + "c" * (len(cols) - 1))
        buf = StringIO()

        buf.write(r"\begin{table}[htbp]" + "\n")
        if center:
            buf.write(r"\centering" + "\n")
        buf.write(r"\scriptsize" + "\n")
        buf.write(r"\begin{tabular}{" + colspec + "}\n")
        buf.write(r"\toprule" + "\n")
        buf.write(" & ".join(str(c) for c in cols) + r" \\" + "\n")
        buf.write(r"\midrule" + "\n")

        prev_primary = None
        prev_secondary = None
        for _, row in df.iterrows():
            cur_primary = row[primary]
            cur_secondary = row[secondary]

            if prev_primary is not None and cur_primary != prev_primary:
                buf.write(midrule_cmd + "\n")
                prev_secondary = None
            elif prev_secondary is not None and cur_secondary != prev_secondary:
                buf.write(dash_cmd + "\n")

            buf.write(" & ".join(_latex_fmt_cell(row[c]) for c in cols) + r" \\" + "\n")
            prev_primary = cur_primary
            prev_secondary = cur_secondary

        buf.write(r"\bottomrule" + "\n")
        buf.write(r"\end{tabular}" + "\n")
        buf.write(r"\caption{" + caption.strip() + "}" + "\n")
        buf.write(r"\label{" + label + "}" + "\n")
        buf.write(r"\end{table}" + "\n")
        return buf.getvalue()

    # -----------------------------
    # LaTeX output
    # -----------------------------
    caption = r"""
    Algebraic properties of zero-dimensional calibration tasks grouped by variable count and pattern.
    \red{\textit{Views}}: min required views. \red{$S_N$}: numeric solutions via monoHC.
    """

    latex_str = dataframe_to_latex_grouped(
        df_results,
        caption=caption,
        label="tab:dim0-task-stats",
        colspec="lcccccccc",   # 9 columns: Task | Vars | ω | Views | Andr | Min-roots | Max-roots | Min | Max
        primary="Vars",
        secondary=omega_col,
    )

    # Write output file
    with open(out_tex, "w", encoding="utf-8") as f:
        f.write(latex_str)

    print(f"[OK] wrote {out_tex}")


# -------------------------------------
if __name__ == "__main__":
    main()
