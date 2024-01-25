import os
import matplotlib.pyplot as plt
import RMSF_visualizer

def plot_rmsd(rootpath, directory, destination_root_path, chain_labels):
    """
    Plot RMSD (Root Mean Square Deviation) data over time for different protein chains.

    Parameters:
    - rootpath (str): The root path for the project.
    - directory (str): The directory containing RMSD data files for each protein chain.
    - destination_root_path (str): The root path for saving the generated plots.
    - chain_labels (dict): A dictionary mapping chain names to custom labels for legend.

    Returns:
    None. The function generates and saves a plot showing RMSD vs. Time for each protein chain.

    Example:
    plot_rmsd('/path/to/project', '/path/to/rmsd_data', '/path/to/save/plots', {'A': 'Chain A', 'B': 'Chain B'})
    """
    # Create a dictionary to store RMSD values for each chain
    rmsd_data = {}

    # Iterate through files in the directory
    for file_name in os.listdir(directory):
        if file_name.endswith('_rmsd.dat'):
            chain_name = file_name.split('_')[0]
            file_path = os.path.join(directory, file_name)

            # Load RMSD values from the file
            with open(file_path, 'r') as f:
                rmsd_values = [float(line.strip()) for line in f]

            rmsd_data[chain_name] = rmsd_values

    # Now, rmsd_data is a dictionary with chain names as keys and RMSD values as lists
    # Can analyze the data as needed.

    # Create a time axis (assuming equal time intervals)
    num_frames = len(list(rmsd_data.values())[0])  # Assuming all chains have the same number of data points
    frames_per_ns = num_frames / 1000.0  # Assuming 2000 frames correspond to 1000 ns
    time_axis = [frame / frames_per_ns for frame in range(num_frames)]  # Rescale to nanoseconds

    # Plot the RMSD data for each chain with custom legend labels
    for chain_name, rmsd_values in rmsd_data.items():
        label = f'{chain_labels["chain_labels"].get(chain_name, chain_name)} ({chain_name})'

################################################################# Get rid of below if and un-tab the plt.plt() to show all labels & curves###################
        if chain_labels["chain_labels"].get(chain_name, chain_name) in ["FkpA", "RbsB", "SpeA"]:
            plt.plot(time_axis, rmsd_values, label=label)
#############################################################################################################################################################

    # Set custom x-axis ticks every 100 ns
    custom_ticks = range(0, int(max(time_axis)) + 100, 100)
    plt.xticks(custom_ticks, fontsize=16)  # Set the fontsize for x-axis tick labels

    # Flatten the nested list of values
    flat_values = [item for sublist in rmsd_data.values() for item in sublist]
    # Round up the maximum value and down to the minimum
    rounded_max_value = int(round(max(flat_values)+1.5))
    rounded_min_value = int(round(min(flat_values)))
    ## Set the y-axis ticks every 2 Ångstrom
    y_ticks = range(rounded_min_value, rounded_max_value, 2)
    plt.yticks(y_ticks, fontsize=16)  # Set the fontsize for y-axis tick labels

    # Remove y-axis white space and add labels with larger fonts and legend with larger font size
    plt.xlabel('Time (ns)', fontsize=18)
    plt.ylabel('RMSD (Å)', fontsize=18)
    plt.title('RMSD vs. Time', fontsize=24)

    # Adjust the figure size to make room for the legend to the right
    plt.gcf().set_size_inches(10, 6)

    # Add the legend to the right of the plot
    plt.legend(loc='upper right', fontsize=16, bbox_to_anchor=(1.1, 1))
    # Add the legend in the middle bottom of the plot within
    #plt.legend(loc='upper center',  bbox_to_anchor=(0.5, 0.20), ncol=6, fancybox=True, shadow=True)

    # Save plot
    RMSF_visualizer.get_save_path_and_save_plot(plt, rootpath, rmsf_results_path=directory, plot_destination_root=destination_root_path,
                                plot_name="RMSD_all_from_that_take__FkpA_RbsB_SpeA")

def plot_rmsd_minus_250_ns(rootpath, directory, destination_root_path, chain_labels):
    """
    plot_rmsd() but it cuts out the first 250 ns while still keeping the absolute scale.
    """
    # Create a dictionary to store RMSD values for each chain
    rmsd_data = {}

    # Iterate through files in the directory
    for file_name in os.listdir(directory):
        if file_name.endswith('_rmsd.dat'):
            chain_name = file_name.split('_')[0]
            file_path = os.path.join(directory, file_name)

            # Load RMSD values from the file
            with open(file_path, 'r') as f:
                rmsd_values = [float(line.strip()) for line in f]

            rmsd_data[chain_name] = rmsd_values

    # Now, rmsd_data is a dictionary with chain names as keys and RMSD values as lists
    # Can analyze the data as needed.

    # Create a time axis (assuming equal time intervals)
    num_frames = len(list(rmsd_data.values())[0])  # Assuming all chains have the same number of data points
    frames_per_ns = num_frames / 1000.0  # Assuming 2000 frames correspond to 1000 ns
    # Exclude the first 250 ns from the time axis
    time_axis = [(frame) / frames_per_ns for frame in range(int(round(250*frames_per_ns)), num_frames)]  # Rescale to nanoseconds

    # Plot the RMSD data for each chain with custom legend labels
    for chain_name, rmsd_values in rmsd_data.items():
        # Exclude the first 250 ns from the RMSD values
        rmsd_values = rmsd_values[int(round(250*frames_per_ns)):]
        label = f'{chain_labels["chain_labels"].get(chain_name, chain_name)} ({chain_name})'

################################################################# Get rid of below if and un-tab the plt.plt() to show all labels & curves###################
        if chain_labels["chain_labels"].get(chain_name, chain_name) in ["FkpA", "RbsB", "SpeA"]:
            plt.plot(time_axis, rmsd_values, label=label)
#############################################################################################################################################################


    # Set custom x-axis ticks every 100 ns
    # custom_ticks = range(250, int(max(time_axis)) + 100, 100)
    # plt.xticks(custom_ticks, fontsize=16)  # Set the fontsize for x-axis tick labels


    # Set custom x-axis ticks every 100 ns starting from 250 ns
    custom_ticks = range(250, int(max(time_axis)) + 100, 100)
    plt.xticks(custom_ticks, [str(tick) for tick in custom_ticks], fontsize=16)  # Set the fontsize for x-axis tick labels
    # Set x-axis limits to start from 0 ns and go up to 750 ns
    plt.xlim(250, 1001)


    # Flatten the nested list of values
    flat_values = [item for sublist in rmsd_data.values() for item in sublist]
    # Round up the maximum value and down to the minimum
    rounded_max_value = int(round(max(flat_values)+1.5))
    rounded_min_value = int(round(min(flat_values)))
    ## Set the y-axis ticks every 2 Ångstrom
    y_ticks = range(rounded_min_value, rounded_max_value, 2)
    plt.yticks(y_ticks, fontsize=16)  # Set the fontsize for y-axis tick labels

    # Remove y-axis white space and add labels with larger fonts and legend with larger font size
    plt.xlabel('Time (ns)', fontsize=18)
    plt.ylabel('RMSD (Å)', fontsize=18)
    plt.title('RMSD vs. Time', fontsize=24)

    # Adjust the figure size to make room for the legend to the right
    plt.gcf().set_size_inches(10, 6)

    # Add the legend to the right of the plot
    plt.legend(loc='upper right', fontsize=16, bbox_to_anchor=(1.1, 1))
    # Add the legend in the middle bottom of the plot within
    #plt.legend(loc='upper center',  bbox_to_anchor=(0.5, 0.20), ncol=6, fancybox=True, shadow=True)

    # Save plot
    RMSF_visualizer.get_save_path_and_save_plot(plt, rootpath, rmsf_results_path=directory, plot_destination_root=destination_root_path,
                                plot_name="RMSD_all_from_that_take_minus_250_ns_at_beginning__FkpA_RbsB_SpeA")



def plt_dat_files(root_path, destination_root_path, results_folder="rmsd_results", all_takes_rmsd=True, rmsd_minus_250ns=True):
    RMSF_visualizer.recreate_plots_structure(root_path, destination_root_path, target_name=results_folder)
    subdirectories = RMSF_visualizer.find_subdirectories(path=root_path, target_name=results_folder, exclude_path=os.path.join(destination_root_path, "plots"))
    for subdirectory in subdirectories:
        chain_labels = RMSF_visualizer.read_protein_names(subdirectory, results_folder)
        if all_takes_rmsd:
            plot_rmsd(root_path,directory=subdirectory, destination_root_path = destination_root_path, chain_labels=chain_labels)
        if rmsd_minus_250ns:
            plot_rmsd_minus_250_ns(root_path, directory=subdirectory, destination_root_path=destination_root_path, chain_labels=chain_labels)


# Example usage
if __name__ == "__main__":
    root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure"
    destination_root_path = root_path
    #plt_dat_files(root_path, destination_root_path, results_folder="rmsd_results", all_takes_rmsd=True, rmsd_minus_250ns=True)

    root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/1_monomer/Take_5/"
    directory = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/1_monomer/Take_5/rmsd_results"
    chain_labels = RMSF_visualizer.read_protein_names(root_path, last_folder_name="rmsd_results")
    plot_rmsd_minus_250_ns(root_path,directory, destination_root_path, chain_labels)