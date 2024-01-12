import os
import matplotlib.pyplot as plt
import numpy as np
import yaml


def extract_parent_path(file_path, last_folder_name = "rmsf_results"):
    # Split the file path into components
    path_components = file_path.split(os.path.sep)

    # Check if the last folder is "rmsf_results" and remove it
    if path_components[-1] == last_folder_name:
        path_components = path_components[:-1]

    # Join the path components back together
    parent_path = os.path.join(*path_components)

    return parent_path

def read_protein_names(file_path, last_folder_name = "rmsf_results"):
    new_path = extract_parent_path(file_path, last_folder_name = last_folder_name)
    yaml_name = "protein_names.yaml"
    protein_file = os.path.join("/", new_path, yaml_name)
    try:
        with open(protein_file, 'r') as file:
            chain_labels = yaml.safe_load(file)
            return chain_labels
    except FileNotFoundError:
        print(f"Error: File '{protein_file}' not found.")
        return None
    except yaml.YAMLError as e:
        print(f"Error parsing YAML file: {e}")
        return None

def find_subdirectories(path, target_name="rmsf_results", exclude_path=None):
    """
    Recursively search for subdirectories with a specific name, excluding a specific path.

    Parameters:
    - path (str): The starting path for the search.
    - target_name (str): The name of the subdirectory to search for.
    - exclude_path (str): The path to exclude from the search.

    Returns:
    - List[str]: A list of paths to the found subdirectories.
    """
    results = []

    # Walk through the directory tree
    for root, dirs, files in os.walk(path):
        # Check if the current root starts with the exclude_path
        if exclude_path and root.startswith(exclude_path):
            continue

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
    destination_rootpath = os.path.join(destination_root, "plots")
    result_directories = find_subdirectories(source_path, target_name=target_name, exclude_path=destination_rootpath)

    for result_directory in result_directories:
        # Generate the corresponding destination path
        relative_path = os.path.relpath(result_directory, source_path)
        destination_path = os.path.join(destination_root, "plots", relative_path)

        # Recreate the directory structure up to "rmsf_results" in the "plots" folder
        os.makedirs(destination_path, exist_ok=True)

def get_save_path_and_save_plot(plt, rootpath, rmsf_results_path, plot_destination_root, plot_name):
    # Generate the corresponding destination path for saving the plot
    relative_path = os.path.relpath(rmsf_results_path, rootpath)
    plot_save_path = os.path.join(plot_destination_root, "plots", relative_path, (f"{plot_name}.png"))
    # Save the plot
    print("Plot saved:", plot_save_path)
    plt.savefig(plot_save_path)
    plt.close()

def get_save_path_and_save_plot_in_new_folder(plt, rootpath, rmsf_results_path, plot_destination_root, plot_name, folder_name="", dpi=300):
    '''
    replaces get_save_path_and_save_plot() -> need to find all usages and replace with new.

     - dpi gives dots per inch, increae for higher resolution.
    '''
    # Generate the corresponding destination path for saving the plot
    relative_path = os.path.relpath(rmsf_results_path, rootpath)
    new_folder_path = os.path.join(plot_destination_root, "plots", relative_path, folder_name)
    if not os.path.exists(new_folder_path):
        os.mkdir(new_folder_path)
    plot_save_path = os.path.join(new_folder_path, (f"{plot_name}.png"))
    # Save the plot
    print("Plot saved:", plot_save_path)
    plt.savefig(plot_save_path, dpi=dpi)
    plt.close()

def plot_rmsf(rootpath, directory, destination_root_path, chain_labels):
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
    # for chain_name, data in rmsf_data.items():
    #     label = f'{chain_labels["chain_labels"].get(chain_name, chain_name)} ({chain_name})'
    #     #plt.plot(data['residue_numbers'], data['rmsf_values'], label=label)
    #     plt.fill_between(data['residue_numbers'], data['rmsf_values'], label=label, alpha=0.7)

    # Set a larger figure size
    plt.figure(figsize=(13, 7))  # Adjust the values (width, height) as needed

    # Plot the waterfall RMSF data for each chain with vertical shifting
    protein_idx = 0
    for chain_name, data in rmsf_data.items():
        label = f'{chain_labels["chain_labels"].get(chain_name, chain_name)} ({chain_name})'
        plt.plot(data['residue_numbers'], data['rmsf_values'] + protein_idx * 2, label=label, alpha=0.7)
        protein_idx += 1

    # Set labels and title
    plt.xlabel('Residue Number')
    plt.ylabel('RMSF')
    plt.title('RMSF vs. Residue Number')

    # Add faint grid
    plt.grid(alpha=0.4)
    # Add legend
    plt.legend()

    # Save plot
    get_save_path_and_save_plot(plt, rootpath, rmsf_results_path=directory, plot_destination_root= destination_root_path, plot_name= "RMSF_waterfall")



def plt_dat_files(root_path, destination_root_path, results_folder="rmsf_results"):
    recreate_plots_structure(root_path, destination_root_path, target_name=results_folder)
    subdirectories = find_subdirectories(path = root_path, target_name=results_folder, exclude_path=os.path.join(destination_root_path, "plots"))
    for subdirectory in subdirectories:
        chain_labels = read_protein_names(subdirectory, results_folder)
        plot_rmsf(root_path,directory=subdirectory, destination_root_path = destination_root_path, chain_labels=chain_labels)



# Example usage
if __name__ == "__main__":
    root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure"
    destination_root_path = "/home/akv16273/Desktop/"
    plt_dat_files(root_path, destination_root_path, results_folder="rmsf_results")