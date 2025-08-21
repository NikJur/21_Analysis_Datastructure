import os
import matplotlib.pyplot as plt
import RMSF_visualizer
import numpy as np
import pandas as pd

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
        if chain_labels["chain_labels"].get(chain_name, chain_name) in ["FkpA", "RbsB", "SpeA", "SpeA (Take 1)", "SpeA (Take 2)", "SpeA (Take 3)", "SpeA (Take 4)", "SpeA (Take 5)",
                                                                        "FkpA (Take 1)", "FkpA (Take 2)", "FkpA (Take 3)", "FkpA (Take 4)", "FkpA (Take 5)",
                                                                        "RbsB (Take 1)", "RbsB (Take 2)", "RbsB (Take 3)", "RbsB (Take 4)", "RbsB (Take 5)"]:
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

    # Set a larger figure size
    plt.figure(figsize=(13, 7))  # Adjust the values (width, height) as needed

    # Plot the RMSD data for each chain with custom legend labels
    for chain_name, rmsd_values in rmsd_data.items():
        # Exclude the first 250 ns from the RMSD values
        rmsd_values = rmsd_values[int(round(250*frames_per_ns)):]
        label = f'{chain_labels["chain_labels"].get(chain_name, chain_name)} ({chain_name})'

################################################################# Get rid of below if and un-tab the plt.plt() to show all labels & curves###################
        if chain_labels["chain_labels"].get(chain_name, chain_name) in ["FkpA", "RbsB", "SpeA", "SpeA (Take 1)", "SpeA (Take 2)", "SpeA (Take 3)", "SpeA (Take 4)", "SpeA (Take 5)",
                                                                        "FkpA (Take 1)", "FkpA (Take 2)", "FkpA (Take 3)", "FkpA (Take 4)", "FkpA (Take 5)",
                                                                        "RbsB (Take 1)", "RbsB (Take 2)", "RbsB (Take 3)", "RbsB (Take 4)", "RbsB (Take 5)"]:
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

def csv_pandas_2col_SD_saver(dir_csv_filename, csv_column_name, average_rmsf, std_rmsf):
    if os.path.exists(dir_csv_filename):
        # Load existing DataFrame
        df_rmsf = pd.read_csv(dir_csv_filename)
    else:
        # Create a new DataFrame if the CSV file doesn't exist
        df_rmsf = pd.DataFrame(columns=['Average_RMSF', 'SD_RMSF'])

    # Append new data to the DataFrame
    df_new_data = pd.DataFrame({f'{csv_column_name}_Average_RMSF': average_rmsf,
                                f'{csv_column_name}_SD_RMSF': std_rmsf})

    # Save the DataFrame to the CSV file
    df_rmsf = pd.concat([df_rmsf, df_new_data], axis=1)
    df_rmsf.to_csv(dir_csv_filename, index=False)

def plot_averaged_rmsf(rootpath, directory, destination_root_path, chain_labels):
    # Get all files in the directory ending with "_rmsd.dat"
    rmsd_files = [file for file in os.listdir(directory) if file.endswith('_rmsd.dat')]
    if not rmsd_files:
        print("No RMSD files found in the specified directory.")
        return

    # Create a dictionary to store RMSD data for each chain
    rmsd_data = {}

    # Iterate through RMSD files
    for file_name in rmsd_files:
        chain_name = file_name.split('_')[0]
        file_path = os.path.join(directory, file_name)

        # Load RMSF values from the file
        data = np.loadtxt(file_path)
        rmsd_values = data[:]

        rmsd_data[chain_name] = {'rmsd_values': rmsd_values}

    # Set a larger figure size
    plt.figure(figsize=(6, 4))  # Adjust the values (width, height) as needed

    # Create arrays to store the average and standard deviation (or error) values
    average_rmsd = np.zeros_like(rmsd_data[list(rmsd_data.keys())[0]]['rmsd_values'])
    std_rmsd = np.zeros_like(rmsd_data[list(rmsd_data.keys())[0]]['rmsd_values'])
    # Calculate the average and standard deviation (or error) for each residue position
    for chain_name, data in rmsd_data.items():
        average_rmsd += data['rmsd_values']
    # Calculate the average
    average_rmsd /= len(rmsd_data)
    # Calculate the standard deviation (or error)
    for chain_name, data in rmsd_data.items():
        std_rmsd += (data['rmsd_values'] - average_rmsd) ** 2
    std_rmsd = np.sqrt(std_rmsd / len(rmsd_data))
#######Change column name prefix!! ########################################################and csv name####
    csv_pandas_2col_SD_saver(dir_csv_filename="/home/akv16273/Desktop/FkpA_RMSD_averages.csv", csv_column_name="M2 PW",
                        average_rmsf=average_rmsd, std_rmsf=std_rmsd)
#####################################################
    # Plot the average RMSD with error bars
    plt.fill_between(range(0,len(average_rmsd)), average_rmsd - std_rmsd, average_rmsd + std_rmsd, color='black', alpha=0.2,
                     label='Error Region', edgecolor=None)
    plt.plot(average_rmsd, label='Average RMSD', color='black', alpha=0.9)
    # Set labels and title
    plt.xlabel('Time (ns)')
    plt.ylabel('RMSD')
    plt.title('Average RMSD with error')

    # Add faint grid
    plt.grid(alpha=0.4)
    # Add legend
    plt.legend()
    # Save plot
    RMSF_visualizer.get_save_path_and_save_plot_in_new_folder(plt=plt, rootpath=rootpath, rmsf_results_path=directory, plot_destination_root= destination_root_path,
                                plot_name= "RMSD_averaged__FkpA_across_takes", folder_name="", dpi=600)

def plot_average_rmsd_across_all_from_csv(csv_file):
    None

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
    plt_dat_files(root_path, destination_root_path, results_folder="rmsd_results", all_takes_rmsd=True, rmsd_minus_250ns=False)

    # root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/RbsB_across_takes/"
    # directory = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/RbsB_across_takes/rmsd_results/"
    # chain_labels = RMSF_visualizer.read_protein_names(root_path, last_folder_name="rmsd_results")
    # plot_rmsd(root_path, directory, destination_root_path, chain_labels)
    # plot_rmsd_minus_250_ns(root_path,directory, destination_root_path, chain_labels)
    #
    # plot_averaged_rmsf(root_path, directory, destination_root_path, chain_labels)

    # csv_file_path = 'RbsB_RMSD_averages.csv'
    ### currently in DELETE.py
    #plot_average_rmsd_across_all_from_csv(csv_file_path)