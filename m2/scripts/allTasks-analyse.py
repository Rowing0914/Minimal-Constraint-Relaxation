import argparse
import os
import pandas as pd

# ---- argparse for paths ----
parser = argparse.ArgumentParser(description="Aggregate results with optional path overrides.")
parser.add_argument("--dir-sym", default="../results/rerun-sym/", help="Path to symbolic CSVs directory")
parser.add_argument("--dir-monoHC", default="../results/monoHC/", help="Path to monoHC CSVs directory")
parser.add_argument("--output-dir", default="../results/all-tasks/", help="Path to output directory")
args = parser.parse_args()
# ----------------------------

# Directories
dir_sym = args.dir_sym
dir_monoHC = args.dir_monoHC
output_dir = args.output_dir
os.makedirs(output_dir, exist_ok=True)

# Mapping from task to number of symbolic unknowns
task_to_vars = {
    "f1000": 1, "1g000": 1, "ff000": 1,
    "fg000": 2, "f1u00": 2, "f100s": 2, "1g0v0": 2, "11u00": 2, "110v0": 2, "1100s": 2,
    "fgu00": 3, "fg0v0": 3, "fg00s": 3, "f1u0s": 3, "f10v0": 3,
    "1gu00": 3, "1g00s": 3, "11u0s": 3, "ffu00": 3, "ff0v0": 3, "ff00s": 3,
    "fgu0s": 4, "fg0vs": 4, "f10vs": 4, "1gu0s": 4, "1g0vs": 4, "110vs": 4, "ffu0s": 4, "ff0vs": 4,
    "fguvs": 5, "fguv0": 5, "f1uvs": 5, "f1uv0": 5,
    "1guvs": 5, "1guv0": 5, "11uvs": 5, "11uv0": 5, "ffuvs": 5, "ffuv0": 5
}

def simulate_merge(df, group_cols):
    df_copy = df.copy()
    for col in group_cols:
        last_val = None
        for i in df_copy.index:
            val = df_copy.loc[i, col]
            if val == last_val:
                df_copy.loc[i, col] = ""
            else:
                last_val = val
    return df_copy

# Collect all records
records = []

# Iterate over symbolic files
for filename in os.listdir(dir_sym):
    if not filename.endswith(".csv") or "summary" in filename:
        continue

    base = filename[:-4]
    print(f"Processing {filename}")
    parts = base.split("-")
    if len(parts) < 4:
        continue
    task = parts[0]
    relax_pattern = "-".join(parts[1:4])

    if task not in task_to_vars:
        continue
    numVars = task_to_vars[task]

    # Load symbolic CSV
    df_sym = pd.read_csv(os.path.join(dir_sym, filename))

    # Merge with monoHC if available
    mono_path = os.path.join(dir_monoHC, filename)
    df_mono = pd.read_csv(mono_path) if os.path.exists(mono_path) else None
    if df_mono is not None:
        df_merged = pd.merge(df_sym, df_mono, on="eqs", how="left")
    else:
        df_merged = df_sym.copy()
        df_merged["numSols"] = pd.NA

    # Group and collect
    grouped = (
        df_merged.groupby(["dim", "deg", "numSols"])
        .size()
        .reset_index(name="count")
    )

    print(grouped)
    for _, row in grouped.iterrows():

        if type(row["numSols"]) == str:
            numSols = eval(row["numSols"])
            # if type(numSols) != int:
            #     numSols *= 10
        else:
            numSols = row["numSols"]
        
        if type(row["deg"]) == str:
            deg = eval(row["deg"])
            # if type(deg) != int:
            #     deg *= 10
        else:
            deg = row["deg"]
        
        if type(row["dim"]) == str:
            dim = eval(row["dim"])
            # if type(dim) != int:
            #     dim *= 10
        else:
            dim = row["dim"]

        records.append({
            "task": task,
            "relax-pattern": relax_pattern,
            "numVars": numVars,
            "dim": int(dim) if pd.notna(dim) else None,
            "deg": int(deg) if pd.notna(deg) else None,
            "numSols": int(numSols) if pd.notna(numSols) else None,
            "count": int(row["count"])
        })

# Build full DataFrame
agg_df = pd.DataFrame(records)

# Frequency per (task, relax-pattern)
agg_df["frequency"] = agg_df.groupby(["task", "relax-pattern"])["count"].transform(lambda x: x / x.sum())

# Use 0.1% threshold consistently (0.001). Change to 0.01 if you really meant 1%.
threshold = 0.001  # 0.1% as a decimal
agg_df = agg_df[agg_df["frequency"] >= threshold].copy()

# 2 views if relax-pattern contains exactly two '0' tokens; else 3
agg_df["numViews"] = agg_df["relax-pattern"].apply(lambda x: 2 if isinstance(x, str) and x.count("0") == 2 else 3)

# Save full merged results (CSV instead of XLSX)
agg_df_sorted = agg_df.sort_values(
    ["task", "relax-pattern", "dim", "deg", "numSols"]
).reset_index(drop=True)

# (Optional) also keep an un-sparsified version for programmatic use
agg_df_sorted.to_csv(os.path.join(output_dir, "full-raw.csv"), index=False)
