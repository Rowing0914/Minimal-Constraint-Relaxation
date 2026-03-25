import pandas as pd, ast, re, argparse, glob, os
from tqdm import tqdm

TARGET_PAIRS = {
    (0, 1), (0, 2), (1, 2),
    (4, 7), (4, 9), (7, 9),
    (8, 12), (8, 14), (12, 14),
}

def parse_combo_groups(s: str):
    """Convert strings like '{{5}, {5, 6}, {6, 10}}' to [[5], [5,6], [6,10]]."""
    s2 = s.strip().replace("{", "[").replace("}", "]").replace('"', "").replace("'", "")
    try:
        obj = ast.literal_eval(s2)
    except Exception:
        inner = re.findall(r"\[(.*?)\]", s2)
        obj = [list(map(int, re.findall(r"\d+", part))) for part in inner]
    groups = []
    for g in obj:
        if isinstance(g, (list, tuple, set)):
            groups.append(sorted(int(x) for x in g))
        else:
            groups.append([int(g)])
    return groups

def to_pair(lst):
    if isinstance(lst, list) and len(lst) == 2:
        return tuple(sorted(int(x) for x in lst))
    return None

def analyse_dim(df, dim_val):
    """Filter by dim and compute per-pair hit counts."""
    sub = df[df["dim"] == dim_val]
    if sub.empty:
        return 0, pd.Series(0, index=sorted(TARGET_PAIRS), dtype=float)

    underconst = sub["dim"] > 0
    matches = underconst & (sub["pair2"].isin(TARGET_PAIRS) | sub["pair3"].isin(TARGET_PAIRS))
    total = matches.sum()

    def row_pairs(r):
        ps = []
        if r["pair2"] in TARGET_PAIRS:
            ps.append(r["pair2"])
        if r["pair3"] in TARGET_PAIRS:
            ps.append(r["pair3"])
        return list(set(ps))

    sub_hits = sub[matches].copy()
    sub_hits["hit_pairs"] = sub_hits.apply(row_pairs, axis=1)

    per_pair = (
        sub_hits.explode("hit_pairs")
                .dropna(subset=["hit_pairs"])
                .groupby("hit_pairs")
                .size()
                .reindex(sorted(TARGET_PAIRS))
                .fillna(0)
                .astype(float)
    )
    return total, per_pair

def main():
    parser = argparse.ArgumentParser(description="Average dim=1 and dim=2 pair counts across merged-seed CSVs.")
    parser.add_argument("--input-dir", type=str, default="results",
                        help="Directory containing merged-seed*.csv files (default: results)")
    args = parser.parse_args()

    pattern = os.path.join(args.input_dir, "merged-seed*.csv")
    files = sorted(glob.glob(pattern))
    if not files:
        raise FileNotFoundError(f"No merged-seed*.csv files found in {args.input_dir}")

    dim1_totals, dim2_totals = [], []
    dim1_list, dim2_list = [], []

    print(f"Processing {len(files)} CSVs from '{args.input_dir}'...\n")

    for f in tqdm(files, desc="Analysing CSVs", unit="file"):
        df = pd.read_csv(f)
        df["groups"] = df["eqs"].apply(parse_combo_groups)
        df["pair2"] = df["groups"].apply(lambda g: to_pair(g[1]) if len(g) > 1 else None)
        df["pair3"] = df["groups"].apply(lambda g: to_pair(g[2]) if len(g) > 2 else None)

        t1, p1 = analyse_dim(df, 1)
        t2, p2 = analyse_dim(df, 2)

        dim1_totals.append(t1)
        dim2_totals.append(t2)
        dim1_list.append(p1)
        dim2_list.append(p2)

    avg_dim1 = pd.concat(dim1_list, axis=1).mean(axis=1)
    avg_dim2 = pd.concat(dim2_list, axis=1).mean(axis=1)
    total1 = sum(dim1_totals) / len(dim1_totals)
    total2 = sum(dim2_totals) / len(dim2_totals)

    print(f"\nAveraged results across {len(files)} files in '{args.input_dir}':")

    print("\n=== dim = 1 ===")
    print(f"Total matches (avg): {total1:.2f}")
    for pair, val in avg_dim1.items():
        print(f"  {pair}: {val:.2f}")

    print("\n=== dim = 2 ===")
    print(f"Total matches (avg): {total2:.2f}")
    for pair, val in avg_dim2.items():
        print(f"  {pair}: {val:.2f}")

if __name__ == "__main__":
    main()