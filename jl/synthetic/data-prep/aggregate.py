import pandas as pd
import glob
import os
import argparse

def merge_csvs(input_dir, output_file):
    # find all CSVs in the directory
    csv_files = glob.glob(os.path.join(input_dir, "*.csv"))
    if not csv_files:
        print("No CSV files found in the directory.")
        return

    # read and concatenate
    df_list = [pd.read_csv(f) for f in csv_files]
    merged_df = pd.concat(df_list, ignore_index=True)

    # ensure output directory exists
    out_dir = os.path.dirname(output_file)
    if out_dir:  # avoid mkdir on empty string if output is in current dir
        os.makedirs(out_dir, exist_ok=True)

    # save merged result
    merged_df.to_csv(output_file, index=False)
    print(f"Merged {len(csv_files)} files into {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge multiple CSV files into one aggregated CSV.")
    parser.add_argument("--input-dir", type=str, required=True,
                        help="Directory containing CSV files.")
    parser.add_argument("--output-file", type=str, default="merged_output.csv",
                        help="Output CSV file (default: merged_output.csv).")

    args = parser.parse_args()
    merge_csvs(args.input_dir, args.output_file)
