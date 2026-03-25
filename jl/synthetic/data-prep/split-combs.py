import os
import random
import numpy as np
import argparse

# Set up argparse to accept parameters
parser = argparse.ArgumentParser(description="Split file into N parts.")
parser.add_argument("--N", type=int, required=True, help="Number of parts to split the file into")
parser.add_argument("--in_path", type=str, required=True, help="Path to the input file")
parser.add_argument("--out_path", type=str, required=True, help="Base path for the output files (directory included)")
parser.add_argument("--file_ext", type=str, default="m2", help="File extension for the output files")
args = parser.parse_args()

# Ensure the output directory exists
output_dir = os.path.dirname(args.out_path)
if output_dir and not os.path.exists(output_dir):
    os.makedirs(output_dir)

# Open the file and read all lines
with open(args.in_path, 'r') as f:
    lines = f.readlines()

# Ensure the file has enough lines to split (more than 2 to keep first and last)
if len(lines) < 3:
    print(f"Error: Input file '{args.in_path}' has too few lines to split.")
    exit(1)

# Keep the first and last lines
first_line = lines[0]
last_lines = lines[-1:]

# Split the middle lines into N parts
middle_lines = lines[1:-2]
list_middle_lines = np.array_split(middle_lines, args.N)

# Loop through the split parts and write them to new files
for idx, middle in enumerate(list_middle_lines):
    # Combine first line, split middle lines, and last lines
    sampled_lines = [first_line] + middle.tolist() + last_lines

    # Define the output file name
    sampled_file_path = f"{args.out_path}-{idx}.{args.file_ext}"

    # Write the sampled lines to the new file
    with open(sampled_file_path, 'w') as f_out:
        f_out.writelines(sampled_lines)

    print(f"Created {sampled_file_path}")
