import os
import matplotlib.pyplot as plt
import numpy as np

def plot_rmsf(directory, chain_labels):
    # Get all files in the directory ending with "_rmsf.dat"
    rmsf_files = [file for file in os.listdir(directory) if file.endswith('_rmsf.dat')]

    if not rmsf_files:
        print("No RMSF files found in the specified directory.")
        return

    # Create a dictionary to store RMSF data for each chain
    rmsf_data = {}

    # Iterate through RMSF files
    for file_name in rmsf_files:
        chain_name = file_name.split('_')[0]
        file_path = os.path.join(directory, file_name)

        # Load RMSF values from the file
        data = np.loadtxt(file_path)
        residue_numbers = data[:, 0]
        rmsf_values = data[:, 1]

        rmsf_data[chain_name] = {'residue_numbers': residue_numbers, 'rmsf_values': rmsf_values}

    # Plot the RMSF data for each chain with custom legend labels
    for chain_name, data in rmsf_data.items():
        label = f'{chain_labels.get(chain_name, chain_name)} ({chain_name})'
        plt.plot(data['residue_numbers'], data['rmsf_values'], label=label)

    # Set labels and title
    plt.xlabel('Residue Number')
    plt.ylabel('RMSF')
    plt.title('RMSF vs. Residue Number')

    # Add legend
    plt.legend()

    # Show the plot
    plt.show()

# Example usage:
results_directory = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5/rmsf_results'
chain_labels = {
    'A': 'Ecotin',
    'B': 'GlnH',
    'C': 'YgiW',
    'D': 'FkpA',
    'E': 'OpgG',
    'F': 'RbsB',
    'G': 'GlpQ',
    'H': 'MglB',
    'I': 'NDPK',
    'J': 'Tpx',
    'K': 'TolB',
    'L': 'MalE',
    'M': 'SpeA'
}
plot_rmsf(results_directory, chain_labels)