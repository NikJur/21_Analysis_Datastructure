import csv
import math

def calculate_rmsf_from_B_value(value):
    return abs(math.sqrt((3 / (8 * math.pi**2)) * float(value)))

def extract_symbols(input_file, output_csv):
    # Open input file
    with open(input_file, 'r') as file:
        lines = file.readlines()

    # Extract ResidueID (6th column) and calculate modified B_factor from each row
    residue_ids = [line.split()[5] if len(line.split()) > 5 else '' for line in lines]
    zeros_column = ['0'] * len(residue_ids)
    b_factors = [calculate_rmsf_from_B_value(line[60:66].strip()) if len(line) >= 66 else '' for line in lines]

    # Write to CSV file without whitespaces
    with open(output_csv, 'w', newline='') as csv_file:
        csv_writer = csv.writer(csv_file)
        csv_writer.writerow(['ResidueID', 'Zeros', 'Modified_B_factor'])
        csv_writer.writerows(zip(residue_ids, zeros_column, b_factors))

    print(f"ResidueID, Zeros, and Modified_B_factor extracted and saved to {output_csv} without whitespaces")


# Replace 'input.txt' and 'output.csv' with your actual file names
extract_symbols('1urp.pdb', '1urp.csv')