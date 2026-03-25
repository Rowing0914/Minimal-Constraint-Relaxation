import os
import random
import argparse

random.seed(2025)

# Argument parser for selecting file type and directories
parser = argparse.ArgumentParser(description="Sample lines from M2 or Julia files.")
parser.add_argument("--filetype", choices=["m2", "jl"], required=True, help="Choose file type to process (m2 or jl).")
parser.add_argument("--data-dir", type=str, help="Directory containing the input files.")
parser.add_argument("--output-dir", type=str, help="Directory to save sampled output files.")
parser.add_argument("--input_file", type=str, default=None, help="Directory to save sampled output files.")
parser.add_argument("--num_samples", type=int, default=20, help="Directory to save sampled output files.")
args = parser.parse_args()

# Set default directories if not provided
data_dir = args.data_dir if args.data_dir else f"./data/full-{args.filetype}"
output_dir = args.output_dir if args.output_dir else f"./data/samples-{args.filetype}"

# Set the file extension based on the argument
file_extension = f".{args.filetype}"

# Ensure output directory exists
if not os.path.exists(output_dir):
    os.makedirs(output_dir)

if args.input_file is None:
    # Ensure input directory exists
    if not os.path.exists(data_dir):
        print(f"Error: Input directory '{data_dir}' does not exist.")
        exit(1)

    # Get the list of all the data files with the selected extension
    files = [f for f in os.listdir(data_dir) if f.endswith(file_extension)]
else:
    files = [args.input_file]

# Process each file in the directory
for file_name in files:
    file_path = os.path.join(data_dir, file_name)

    # Open the file and read all lines
    with open(file_path, 'r') as f:
        lines = f.readlines()

    # Ensure the file has enough lines to sample from
    if len(lines) < args.num_samples:  # Needs at least 20 lines (first, last, and 18 sampled)
        print(f"Skipping {file_name} (not enough lines).")
        continue

    # Keep the first and last two lines
    first_line = lines[0]
    last_lines = lines[-2:]

    # Sample 18 lines from the middle part
    middle_lines = lines[1:-2]
    sampled_middle = random.sample(middle_lines, args.num_samples - 2)

    # Combine the first line, sampled lines, and last lines
    sampled_lines = [first_line] + sampled_middle + last_lines

    # Define the output file name
    sampled_file_name = f"{file_name.split('.')[0]}-sampled{file_extension}"
    sampled_file_path = os.path.join(output_dir, sampled_file_name)

    # Write the sampled lines to the new file
    with open(sampled_file_path, 'w') as f_out:
        f_out.writelines(sampled_lines)

    print(f"Sampled lines from {file_name} and saved to {sampled_file_path}")
