import os
import pandas as pd

# Directory containing the text files
directory = './'

# List all .txt files in the directory
txt_files = [f for f in os.listdir(directory) if f.endswith('.txt')]

# Create an empty DataFrame
consolidated_data = pd.DataFrame()

# Iterate through each text file
for txt_file in txt_files:
    # Read the data from each file
    file_path = os.path.join(directory, txt_file)
    data = pd.read_csv(file_path, header=None, names=[txt_file[:-4]])  # Using filename without extension as column name
    # Append the data to the consolidated DataFrame
    consolidated_data = pd.concat([consolidated_data, data], axis=1)

# Save the consolidated data to a CSV file
output_filename = 'consolidated_data.csv'
consolidated_data.to_csv(output_filename, index=False)

print(f"Consolidated data saved to '{output_filename}'")
