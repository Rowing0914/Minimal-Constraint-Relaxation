#!/usr/bin/env python3
import os
import math
import argparse
from itertools import combinations

def choose(n, k):
    """Calculates the binomial coefficient (n choose k)."""
    return math.comb(n, k)

def canonicalise_bc(b, c):
    """
    Make the 2nd and 3rd view-pairs indistinguishable:
    - Sort each pair internally.
    - Lexicographically order (b, c) so that (b, c) and (c, b) collapse.
    Returns (b_sorted, c_sorted) as lists.
    """
    b_sorted = sorted(b)
    c_sorted = sorted(c)
    if tuple(b_sorted) <= tuple(c_sorted):
        return b_sorted, c_sorted
    else:
        return c_sorted, b_sorted

def save_filtered_file(filtered_combs, output_file_path, file_ext):
    """Saves the filtered combinations in the correct format (Macaulay2 or Julia)."""
    with open(output_file_path, "w") as f:
        if file_ext == "m2":
            f.write("combs = {\n")
            for idx, (a, b, c) in enumerate(filtered_combs):
                a_str = ",".join(map(str, a))
                b_str = ",".join(map(str, b))
                c_str = ",".join(map(str, c))
                sep = "" if idx == len(filtered_combs) - 1 else ","
                f.write(f"{{{{{a_str}}},{{{b_str}}},{{{c_str}}}}}{sep}\n")
            f.write("}")
        elif file_ext == "jl":
            f.write("combs = [\n")
            for idx, (a, b, c) in enumerate(filtered_combs):
                a_str = ",".join(map(str, a))
                b_str = ",".join(map(str, b))
                c_str = ",".join(map(str, c))
                sep = "" if idx == len(filtered_combs) - 1 else ","
                f.write(f"([{a_str}], [{b_str}], [{c_str}]){sep}\n")
            f.write("]")

def generate_122(num_each, total_elements, combination_size, save_dir, file_ext):
    """
    Generate only the ordered pattern 1-2-2 across (a, b, c):
      - indices 0..num_each-1             -> a  (store 0-based within block)
      - indices num_each..2*num_each-1    -> b  (store 0-based within block)
      - indices 2*num_each..3*num_each-1  -> c  (store 0-based within block)

    Keep only len(a)==1, len(b)==2, len(c)==2.
    Treat swapping b and c as equivalent via canonicalisation.
    """
    assert total_elements == 3 * num_each, "total_elements must be exactly 3 * num_each"

    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # We'll collect a SET of canonical tuples to dedupe equivalence classes under (b,c) swap.
    # Represent each as (a0, b0, b1, c0, c1) where a0 is the single element of 'a',
    # and (b0,b1), (c0,c1) are the canonicalised 2-sets (sorted internally; (b,c) ordered lexicographically).
    reps = set()

    total_seen = 0
    kept = 0

    for comb in combinations(range(total_elements), combination_size):
        a, b, c = [], [], []
        for x in comb:
            if x <= (num_each - 1):
                a.append(x)  # keep as 0..num_each-1
            elif (num_each - 1) < x <= (2 * num_each - 1):
                b.append(x - num_each)  # shift to 0..num_each-1
            else:
                c.append(x - 2 * num_each)  # shift to 0..num_each-1

        total_seen += 1

        # Strict ordered pattern 1-2-2 (exclude 212, 221)
        if not (len(a) == 1 and len(b) == 2 and len(c) == 2):
            continue

        # Canonicalise (b,c) to make them indistinguishable
        b_can, c_can = canonicalise_bc(b, c)
        a0 = a[0]
        rep = (a0, b_can[0], b_can[1], c_can[0], c_can[1])

        if rep not in reps:
            reps.add(rep)
            kept += 1

    # Convert reps back to list-of-lists [[a],[b],[c]] for output formats
    out = []
    for a0, b0, b1, c0, c1 in sorted(reps):
        out.append([[a0], [b0, b1], [c0, c1]])

    file_path = os.path.join(save_dir, f"1-2-2.{file_ext}")
    save_filtered_file(out, file_path, file_ext)

    return total_seen, len(out), file_path

def main():
    parser = argparse.ArgumentParser(
        description="Generate ONLY the ordered 1-2-2 pattern across (a,b,c) for 3 view-pairs; treat (b,c) as equivalent under swap."
    )
    parser.add_argument("--dir", type=str, default="data/kruppa-1-2-2",
                        help="Directory to save the output file")
    parser.add_argument("--num-each", type=int, default=15,
                        help="Number of elements per view-pair block (a, b, c)")
    parser.add_argument("--total-elements", type=int, default=45,
                        help="Total number of elements (must equal 3 * num-each)")
    parser.add_argument("--combination-size", type=int, default=5,
                        help="Size of each combination (use 5 for 1-2-2)")
    parser.add_argument("--ext", choices=["m2", "jl"], required=True,
                        help="File extension: 'm2' for Macaulay2, 'jl' for Julia")

    args = parser.parse_args()

    print("Generating ONLY ordered 1-2-2 combinations with (b,c) indistinguishable:")
    print(f"- Directory: {args.dir}")
    print(f"- Num Each: {args.num_each}")
    print(f"- Total Elements: {args.total_elements}")
    print(f"- Combination Size: {args.combination_size}")
    print(f"- File Extension: .{args.ext}")

    seen, unique, path = generate_122(
        args.num_each,
        args.total_elements,
        args.combination_size,
        args.dir,
        args.ext
    )

    print(f"Done. Processed {seen} total 5-combinations; kept {unique} unique 1-2-2 classes.")
    print(f"Wrote: {path}")

if __name__ == "__main__":
    main()
