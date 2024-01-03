import os
import shutil
import matplotlib.pyplot as plt
import numpy as np


def find_subdirectories(path, target_name="rmsf_results"):
    """
    Recursively search for subdirectories with a specific name.

    Parameters:
    - path (str): The starting path for the search.
    - target_name (str): The name of the subdirectory to search for.

    Returns:
    - List[str]: A list of paths to the found subdirectories.
    """
    results = []

    # Walk through the directory tree
    for root, dirs, files in os.walk(path):
        # Check if the target_name is in the list of directories
        if target_name in dirs:
            results.append(os.path.join(root, target_name))

    return results

def recreate_plots_structure(source_path, destination_root, target_name="rmsf_results"):
    """
    Recreate the directory structure up to "rmsf_results" subdirectories
    under a new folder named "plots."

    Parameters:
    - source_path (str): The path to search for "rmsf_results" subdirectories.
    - destination_root (str): The root directory where the new "plots" folder will be created.
    - target_name (str): The name of the target subdirectory ("rmsf_results" by default).
    """
    # Get the list of "rmsf_results" subdirectories
    result_directories = find_subdirectories(source_path, target_name=target_name)

    for result_directory in result_directories:
        # Generate the corresponding destination path
        relative_path = os.path.relpath(result_directory, source_path)
        destination_path = os.path.join(destination_root, "plots", relative_path)

        # Recreate the directory structure up to "rmsf_results" in the "plots" folder
        os.makedirs(destination_path, exist_ok=True)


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

# Example usage
if __name__ == "__main__":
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
    #plot_rmsf(results_directory, chain_labels)
    root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure"

    # Example usage:
    destination_root_path = "/home/akv16273/Desktop/"

    recreate_plots_structure(root_path, destination_root_path, target_name="rmsf_results")