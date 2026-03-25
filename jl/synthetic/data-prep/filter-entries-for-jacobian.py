import os
import pandas as pd
from tqdm import tqdm
import argparse
import ast

# ---------------------------
# Reverse mapping utilities
# ---------------------------

def recover_combs_from_eq_ids(eq_ids_row):
    """
    Reverse the Julia index mapping into (c1, c2, c3) lists (0-based).
    Forward mapping (Julia):
        c1 -> i+1          in [1..15]
        c2 -> i+1+15  ->   in [16..30]
        c3 -> i+1+30  ->   in [31..45]
    """
    c1, c2, c3 = [], [], []
    for i in eq_ids_row:
        if 1 <= i <= 15:
            c1.append(i - 1)
        elif 16 <= i <= 30:
            c2.append(i - 16)
        elif 31 <= i <= 45:
            c3.append(i - 31)
        else:
            raise ValueError(f"Index {i} out of expected range 1–45.")
    return (c1, c2, c3)

def combs_to_str(comb_tuple, ext):
    """
    Convert ([..],[..],[..]) to either Julia or M2 string WITH NO SPACES,
    to match how input files are normalised.
      - Julia: "([0],[0,1],[0,1])"
      - M2:    "{{0},{0,1},{0,1}}"
    """
    a, b, c = comb_tuple
    if ext == "jl":
        return f"([{','.join(map(str,a))}],[{','.join(map(str,b))}],[{','.join(map(str,c))}])"
    elif ext == "m2":
        # Macaulay2 uses braces
        return f"{{{{{','.join(map(str,a))}}},{{{','.join(map(str,b))}}},{{{','.join(map(str,c))}}}}}"
    else:
        raise ValueError("Unknown ext for formatting; expected 'jl' or 'm2'")

# ---------------------------
# I/O helpers
# ---------------------------

def read_csv_build_eqs(file_path, ext):
    """
    Reads a CSV and returns a list of canonical 'eq' strings (no spaces),
    suitable for direct string comparison with the file combs.

    If the CSV already has a column 'eqs' (stringified combs in Julia/M2 style),
    we normalise by stripping spaces.

    Otherwise, if it has 'eq_ids' (stringified list like "[1,16,17,31,32]"),
    we recover combs and format them according to 'ext'.
    """
    df = pd.read_csv(file_path)

    if "eqs" in df.columns:
        eqs = [str(x).replace(" ", "") for x in df["eqs"].tolist()]
        return eqs

    if "eq_ids" not in df.columns:
        raise ValueError("CSV must contain either 'eqs' or 'eq_ids' column.")

    # Parse eq_ids and recover combs
    eqs = []
    for raw in tqdm(df["eq_ids"].tolist(), desc="Recovering eqs from eq_ids", unit="row"):
        if isinstance(raw, str):
            ids = ast.literal_eval(raw)
        else:
            # already a list-like
            ids = list(raw)
        comb_tuple = recover_combs_from_eq_ids(ids)
        eqs.append(combs_to_str(comb_tuple, ext))
    return eqs

def read_file(file_path, ext):
    """
    Reads an M2 or Julia file as a list of canonical comb strings (no spaces, no trailing commas).
    - M2 lines look like: "{{...}},"
    - Julia lines look like: "([...]),"
    """
    combs = []
    with open(file_path, 'r') as f:
        for line in tqdm(f, desc=f"Reading {ext.upper()} file", unit="line"):
            s = line.strip().replace(" ", "")
            if ext == "m2":
                if s.startswith("{{") and s.endswith("}},"):
                    s = s[:-1]  # drop trailing comma -> "}}"
                    combs.append(s)
                elif s.startswith("{{") and s.endswith("}}"):
                    combs.append(s)
            elif ext == "jl":
                if s.startswith("([") and s.endswith("]),"):
                    s = s[:-1]  # drop trailing comma -> "])"
                    combs.append(s)
                elif s.startswith("([") and s.endswith("])"):
                    combs.append(s)
    return combs

def filter_combs(combs, eqs):
    """
    Filters out combinations that exist in eqs.
    Use sets for O(1) membership and keep original order.
    """
    eqs_set = set(eqs)
    out = []
    for comb in tqdm(combs, desc="Filtering combinations", unit="comb"):
        if comb not in eqs_set:
            out.append(comb)
    return out

def save_filtered_file(filtered_combs, output_file_path, ext):
    """Saves the filtered combinations to either an M2 or Julia file based on extension."""
    os.makedirs(os.path.dirname(output_file_path), exist_ok=True)
    with open(output_file_path, 'w') as f:
        if ext == "m2":
            f.write("combs = {\n")
            for comb in filtered_combs:
                f.write(f"{comb},\n")
            f.write("}\n")
        elif ext == "jl":
            f.write("combs = [\n")
            for comb in filtered_combs:
                f.write(f"{comb},\n")
            f.write("]\n")

# ---------------------------
# Main
# ---------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Filter combinations in M2 or Julia files using a CSV of known eqs (either 'eqs' or 'eq_ids')."
    )
    parser.add_argument("--ext", choices=["m2", "jl"], required=True,
                        help="Choose file extension: 'm2' for Macaulay2 or 'jl' for Julia")
    parser.add_argument("--result-csv-path", required=True,
                        help="CSV containing either 'eqs' (strings) or 'eq_ids' (list of ints)")
    parser.add_argument("--input-data-path", required=True,
                        help="Path to the input M2 or Julia file that lists all combs")
    parser.add_argument("--output-path", required=True,
                        help="Path to save the filtered output file")
    args = parser.parse_args()

    print(f"Reading CSV file: {args.result_csv_path} ...")
    eqs = read_csv_build_eqs(args.result_csv_path, args.ext)

    print(f"Reading {args.ext.upper()} file: {args.input_data_path} ...")
    combs = read_file(args.input_data_path, args.ext)

    print("Filtering combinations...")
    filtered = filter_combs(combs, eqs)

    print(f"Saving filtered combinations to: {args.output_path} ...")
    save_filtered_file(filtered, args.output_path, args.ext)

    print(f"Filtered file saved successfully: {args.output_path}")
    print(f"Summary: input combs={len(combs)}, excluded={len(combs)-len(filtered)}, remaining={len(filtered)}")

if __name__ == "__main__":
    main()
