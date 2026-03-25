import pandas as pd
import glob
import argparse
from functools import reduce

def load_and_merge_csvs(file_pattern):
    csv_files = sorted(glob.glob(file_pattern))
    if not csv_files:
        raise FileNotFoundError(f"No files found for pattern: {file_pattern}")

    dfs = [pd.read_csv(f) for f in csv_files]

    for i, df in enumerate(dfs):
        df.columns = ['eqs'] + [f"{col}_{i}" for col in df.columns if col != 'eqs']

    merged_df = reduce(lambda left, right: pd.merge(left, right, on='eqs'), dfs)
    return merged_df, len(csv_files)

def compute_aggregates(merged_df, num_files, compute_std=False):
    column_groups = {}
    for col in merged_df.columns:
        if col != 'eqs':
            base = col.rsplit('_', 1)[0]
            column_groups.setdefault(base, []).append(col)

    average_df = merged_df[['eqs']].copy()
    for base_col, variants in column_groups.items():
        average_df[base_col] = merged_df[variants].mean(axis=1)
        if compute_std:
            average_df[f"{base_col}_std"] = merged_df[variants].std(axis=1)

    return average_df

def main():
    parser = argparse.ArgumentParser(description="Average numeric columns across multiple CSV files based on 'eqs'.")
    parser.add_argument('--pattern', type=str, required=True,
                        help="Glob pattern to match CSV files (e.g., './data/0-0-5-sampled-*.csv')")
    parser.add_argument('--output', type=str, default='averaged_results.csv',
                        help="Path to save the averaged result Excel file (must end with .csv)")
    parser.add_argument('--std', action='store_true',
                        help="Include standard deviation columns in the output")

    args = parser.parse_args()

    if not args.output.endswith('.csv'):
        raise ValueError("Output file must end with .csv for CSV format.")

    merged_df, num_files = load_and_merge_csvs(args.pattern)
    # merged_df.to_csv("./results/1-2-2-raw.csv", index=False)
    print(f"Loaded and merged {num_files} files.")
    df = compute_aggregates(merged_df, num_files, compute_std=args.std)
    print(df.shape)

    df.to_csv(args.output, index=False)
    print(f"Saved averaged results to {args.output}")

    # Step 2: Define the columns of interest
    columns_of_interest = [
        "dim", "dim_std", "deg", "deg_std",
        # "omegaPD", "omegaPD_std",
        "degree(SatAs)", "degree(SatAs)_std"
    ]
    # columns_of_interest = ["numSols", "numSols_std", "cntDegenerate", "cntDegenerate_std"]

    # Step 3: Filter the DataFrame
    filtered_df = df[["eqs"] + columns_of_interest]

    # Step 4: Group by the specified columns and collect `eqs` into lists
    group_columns = columns_of_interest
    # group_columns = ["dim", "deg", "degree(SatAs)", "omegaPD", "omegaPD_std"]
    grouped_df = filtered_df.groupby(group_columns)["eqs"].apply(list).reset_index()
    print(grouped_df)

    # Step 5: Add `occurrences` and `probability`
    grouped_df["occurrences"] = grouped_df["eqs"].apply(len)
    del grouped_df["eqs"]
    total = grouped_df["occurrences"].sum()
    grouped_df["probability"] = grouped_df["occurrences"] / total

    # Step 6: (Optional) Save the result
    grouped_df.to_excel(args.output.replace("csv", "xlsx"), index=False)

    # Print sample output
    print(grouped_df)

if __name__ == "__main__":
    main()