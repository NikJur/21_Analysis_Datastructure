import numpy as np

def read_gyrate_file(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if not line.startswith(('#', '@')):  # Skip header lines
                parts = line.split()
                if len(parts) == 5:
                    data.append([float(x) for x in parts])
    return np.array(data)

def calculate_average_difference(filename):
    # Read the file and extract the data
    data = read_gyrate_file(filename)
    
    # Extract the X component (3rd column, index 2) for the first 200 and last 200 rows
    first_200 = data[:200, 2]
    last_200 = data[-200:, 2]
    
    # Calculate the average for both sets
    avg_first_200 = np.mean(first_200)
    avg_last_200 = np.mean(last_200)
    
    # Print the difference
    print(f"Average X component (first 200 entries): {avg_first_200:.5f}")
    print(f"Average X component (last 200 entries): {avg_last_200:.5f}")
    print(f"Difference: {avg_last_200 - avg_first_200:.5f}")

# Call the function with the appropriate filename
calculate_average_difference('RbsB_gyrate.xvg')
