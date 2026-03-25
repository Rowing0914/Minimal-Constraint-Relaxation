import os
import pandas as pd
from tqdm import tqdm
import re
import argparse

def read_csv(file_path):
    """Reads a CSV file and extracts the 'eqs' column."""
    df = pd.read_csv(file_path)
    eqs = df["eqs"].tolist()
    eqs = [eq.replace(" ", "") for eq in eqs]
    return eqs

def read_file(file_path, ext):
    """Reads an M2 or Julia file based on the file extension."""
    combs = []
    with open(file_path, 'r') as f:
        lines = f.readlines()
        for line in tqdm(lines, desc=f"Reading {ext.upper()} file", unit="line"):
            line = line.strip().replace(" ", "")
            if ext == "m2":
                if line.startswith("{{") and line.endswith("}},"):
                    line = line.replace("}},", "}}")
                    combs.append(line)
            elif ext == "jl":
                if line.startswith("([") and line.endswith("]),"):
                    line = line.replace("]),", "])")
                    combs.append(line)
    return combs

def filter_combs(combs, eqs):
    """Filters out combinations that exist in eqs."""
    return [comb for comb in tqdm(combs, desc="Filtering combinations", unit="comb") if comb not in eqs]

def save_filtered_file(filtered_combs, output_file_path, ext):
    """Saves the filtered combinations to either an M2 or Julia file based on extension."""
    # ensure output directory exists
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

def main():
    """Main function to process M2 or Julia files."""
    parser = argparse.ArgumentParser(description="Filter combinations in M2 or Julia files based on a CSV.")
    parser.add_argument("--ext", choices=["m2", "jl"], required=True, help="Choose file extension: 'm2' for Macaulay2 or 'jl' for Julia")
    parser.add_argument("--result-csv-path", required=True, help="Path to the CSV file containing the 'eqs' column")
    parser.add_argument("--input-data-path", required=True, help="Path to the input M2 or Julia file")
    parser.add_argument("--output-path", required=True, help="Path to save the filtered output file")

    args = parser.parse_args()

    print(f"Reading CSV file: {args.result_csv_path} ...")
    eqs = read_csv(args.result_csv_path)

    print(f"Reading {args.ext.upper()} file: {args.input_data_path} ...")
    combs = read_file(args.input_data_path, args.ext)

    print("Filtering combinations...")
    filtered_combs = filter_combs(combs, eqs)

    print(f"Saving filtered combinations to: {args.output_path} ...")
    save_filtered_file(filtered_combs, args.output_path, args.ext)

    print(f"Filtered file saved successfully: {args.output_path}")

if __name__ == "__main__":
    main()
