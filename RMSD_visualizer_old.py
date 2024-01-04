import os
import matplotlib.pyplot as plt
import RMSF_visualizer

# Directory containing RMSD results
results_dir = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/Take_2/rmsd_results'


def plot_rmsd(rootpath, directory, destination_root_path, chain_labels):
    # Get all files in the directory ending with "_rmsd.dat"
    rmsd_files = [file for file in os.listdir(directory) if file.endswith('_rmsd.dat')]

    if not rmsd_files:
        print("No RMSD files found in the specified directory.")
        return

    # Create a dictionary to store RMSF data for each chain
    rmsd_data = {}

    # Iterate through RMSD files
    for file_name in rmsd_files:
        chain_name = file_name.split('_')[0]
        file_path = os.path.join(directory, file_name)

        # Load RMSD values from the file
        data = np.loadtxt(file_path)
        rmsd_values = data[:, 0]

        rmsd_data[chain_name] = {'rmsd_values': rmsd_values}

    # Create a time axis (assuming equal time intervals)
    num_frames = len(list(rmsd_data.values())[0])  # Assuming all chains have the same number of data points
    frames_per_ns = num_frames / 1000.0  # Assuming 2000 frames correspond to 1000 ns
    time_axis = [frame / frames_per_ns for frame in range(num_frames)]  # Rescale to nanoseconds

    # Plot the RMSD data for each chain with custom legend labels
    for chain_name, data in rmsd_data.items():
        label = f'{chain_labels["chain_labels"].get(chain_name, chain_name)} ({chain_name})'
        plt.plot(time_axis, data['rmsd_values'], label=label)

    # Set custom x-axis ticks every 100 ns
    custom_ticks = range(0, int(max(time_axis)) + 100, 100)
    plt.xticks(custom_ticks, fontsize=16)  # Set the fontsize for x-axis tick labels

    # Flatten the nested list of values
    flat_values = [item for sublist in rmsd_data.values() for item in sublist]
    # Round up the maximum value and down to the minimum
    rounded_max_value = int(round(max(flat_values)+1.5))
    rounded_min_value = int(round(min(flat_values)))
    ## Set the y-axis ticks every 1 Ångstrom
    y_ticks = range(rounded_min_value, rounded_max_value, 1)
    plt.yticks(y_ticks, fontsize=16)  # Set the fontsize for y-axis tick labels

    # Remove y-axis white space and add labels with larger fonts and legend with larger font size
    plt.xlabel('Time (ns)', fontsize=18)
    plt.ylabel('RMSD (Å)', fontsize=18)
    plt.title('RMSD vs. Time', fontsize=24)

    # Adjust the figure size to make room for the legend to the right
    plt.gcf().set_size_inches(10, 6)

    # Add the legend to the right of the plot
    #plt.legend(loc='upper right', fontsize=18, bbox_to_anchor=(1.1, 1))
    # Add the legend in the middle bottom of the plot within
    plt.legend(loc='upper center',  bbox_to_anchor=(0.5, 0.20),
              ncol=6, fancybox=True, shadow=True)

    # Show the plot
    plt.show()













    # # Create a dictionary to store RMSD values for each chain
    # rmsd_data = {}
    #
    # # Iterate through files in the directory
    # for file_name in os.listdir(results_dir):
    #     if file_name.endswith('_rmsd.dat'):
    #         chain_name = file_name.split('_')[0]
    #         file_path = os.path.join(results_dir, file_name)
    #
    #         # Load RMSD values from the file
    #         with open(file_path, 'r') as f:
    #             rmsd_values = [float(line.strip()) for line in f]
    #
    #         rmsd_data[chain_name] = rmsd_values
    #
    # # Now, rmsd_data is a dictionary with chain names as keys and RMSD values as lists
    # # Can analyze the data as needed.
    #
    # # Create a time axis (assuming equal time intervals)
    # num_frames = len(list(rmsd_data.values())[0])  # Assuming all chains have the same number of data points
    # frames_per_ns = num_frames / 1000.0  # Assuming 2000 frames correspond to 1000 ns
    # time_axis = [frame / frames_per_ns for frame in range(num_frames)]  # Rescale to nanoseconds
    #
    # # Plot the RMSD data for each chain with custom legend labels
    # for chain_name, rmsd_values in rmsd_data.items():
    #     label = f'{chain_labels.get(chain_name, chain_name)} ({chain_name})'
    #     plt.plot(time_axis, rmsd_values, label=label)
    #
    # # Set custom x-axis ticks every 100 ns
    # custom_ticks = range(0, int(max(time_axis)) + 100, 100)
    # plt.xticks(custom_ticks, fontsize=16)  # Set the fontsize for x-axis tick labels
    #
    # # Flatten the nested list of values
    # flat_values = [item for sublist in rmsd_data.values() for item in sublist]
    # # Round up the maximum value and down to the minimum
    # rounded_max_value = int(round(max(flat_values)+1.5))
    # rounded_min_value = int(round(min(flat_values)))
    # ## Set the y-axis ticks every 1 Ångstrom
    # y_ticks = range(rounded_min_value, rounded_max_value, 1)
    # plt.yticks(y_ticks, fontsize=16)  # Set the fontsize for y-axis tick labels
    #
    # # Remove y-axis white space and add labels with larger fonts and legend with larger font size
    # plt.xlabel('Time (ns)', fontsize=18)
    # plt.ylabel('RMSD (Å)', fontsize=18)
    # plt.title('RMSD vs. Time', fontsize=24)
    #
    # # Adjust the figure size to make room for the legend to the right
    # plt.gcf().set_size_inches(10, 6)
    #
    # # Add the legend to the right of the plot
    # #plt.legend(loc='upper right', fontsize=18, bbox_to_anchor=(1.1, 1))
    # # Add the legend in the middle bottom of the plot within
    # plt.legend(loc='upper center',  bbox_to_anchor=(0.5, 0.20),
    #           ncol=6, fancybox=True, shadow=True)
    #
    # # Show the plot
    # plt.show()



def plt_dat_files(root_path, destination_root_path, results_folder="rmsd_results"):
    RMSF_visualizer.recreate_plots_structure(root_path, destination_root_path, target_name=results_folder)
    subdirectories = RMSF_visualizer.find_subdirectories(path = root_path, target_name=results_folder)
    for subdirectory in subdirectories:
        chain_labels = RMSF_visualizer.read_protein_names(subdirectory)
        plot_rmsd(root_path,directory=subdirectory, destination_root_path = destination_root_path, chain_labels=chain_labels)



# Example usage
if __name__ == "__main__":
    root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure"
    destination_root_path = "/home/akv16273/Desktop/"
    plt_dat_files(root_path, destination_root_path, results_folder="rmsd_results")