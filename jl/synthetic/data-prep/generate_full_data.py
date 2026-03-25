import random
from itertools import combinations
import math
import os
import argparse

def choose(n, k):
    """Calculates the binomial coefficient (n choose k)."""
    return math.comb(n, k)

def generate_combinations(num_each, total_elements, combination_size, save_dir, file_ext):
    """Generates and saves combinations based on grouping conditions."""

    # Ensure the directory exists
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # Generate all possible combinations
    comb_list = combinations(range(total_elements), combination_size)  # Fix: Changed variable name

    # Dictionary to store combinations grouped by sizes of a, b, c
    table = {}

    # Iterate through each combination
    for comb in comb_list:
        a, b, c = [], [], []
        
        for x in comb:
            if x <= (num_each - 1):
                a.append(x)
            elif (num_each - 1) < x <= (2 * num_each - 1):
                b.append(x - num_each)
            elif x > (2 * num_each - 1):
                c.append(x - num_each * 2)
        
        # Group combinations by sizes of a, b, c
        key = f"{len(a)}-{len(b)}-{len(c)}"
        if key not in table:
            table[key] = []
        table[key].append([a, b, c])

    # Write combinations to separate files based on the chosen extension
    for file_name, comb_list in table.items():  # Fix: Changed 'combinations' to 'comb_list'
        file_path = f"{save_dir}/{file_name}.{file_ext}"
        save_filtered_file(comb_list, file_path, file_ext)

def save_filtered_file(filtered_combs, output_file_path, file_ext):
    """Saves the filtered combinations in the correct format (Macaulay2 or Julia)."""
    with open(output_file_path, "w") as f:
        if file_ext == "m2":
            f.write("combs = {\n")
            for idx, comb in enumerate(filtered_combs):
                a, b, c = comb
                a_str = ",".join(map(str, a))
                b_str = ",".join(map(str, b))
                c_str = ",".join(map(str, c))
                
                if idx == len(filtered_combs) - 1:
                    f.write(f"{{{{{a_str}}},{{{b_str}}},{{{c_str}}}}}\n")  # EOF
                else:
                    f.write(f"{{{{{a_str}}},{{{b_str}}},{{{c_str}}}}},\n")
            f.write("}")

        elif file_ext == "jl":
            f.write("combs = [\n")
            for idx, comb in enumerate(filtered_combs):
                a, b, c = comb
                a_str = ",".join(map(str, a))
                b_str = ",".join(map(str, b))
                c_str = ",".join(map(str, c))

                if idx == len(filtered_combs) - 1:
                    f.write(f"([{a_str}], [{b_str}], [{c_str}])\n")  # EOF
                else:
                    f.write(f"([{a_str}], [{b_str}], [{c_str}]),\n")
            f.write("]")

def main():
    """Main function to parse arguments and run the script."""
    parser = argparse.ArgumentParser(description="Generate and save element combinations.")
    parser.add_argument("--dir", type=str, default="data/full3", help="Directory to save the output files")
    parser.add_argument("--num-each", type=int, default=6, help="Number of elements per subset (a, b, c)")
    parser.add_argument("--total-elements", type=int, default=18, help="Total number of elements")
    parser.add_argument("--combination-size", type=int, default=8, help="Size of each combination")
    parser.add_argument("--ext", choices=["m2", "jl"], required=True, help="File extension: 'm2' for Macaulay2, 'jl' for Julia")

    args = parser.parse_args()

    print(f"Generating combinations with:")
    print(f"- Directory: {args.dir}")
    print(f"- Num Each: {args.num_each}")
    print(f"- Total Elements: {args.total_elements}")
    print(f"- Combination Size: {args.combination_size}")
    print(f"- File Extension: .{args.ext}")

    generate_combinations(args.num_each, args.total_elements, args.combination_size, args.dir, args.ext)

    print("Combination generation completed.")

if __name__ == "__main__":
    main()
