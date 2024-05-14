import os
import matplotlib.pyplot as plt
import numpy as np
import yaml
import pandas as pd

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

def get_save_path_and_save_plot_in_new_folder(plt, rootpath, rmsf_results_path, plot_destination_root, plot_name, folder_name="", dpi=600):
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

        ################################################################# Get rid of below if and un-tab the plt.plt() to show all labels & curves###################
        if chain_labels["chain_labels"].get(chain_name, chain_name) in ["FkpA", "RbsB", "SpeA", "SpeA (Take 1)", "SpeA (Take 2)", "SpeA (Take 3)", "SpeA (Take 4)", "SpeA (Take 5)",
                                                                        "FkpA (Take 1)", "FkpA (Take 2)", "FkpA (Take 3)", "FkpA (Take 4)", "FkpA (Take 5)",
                                                                        "RbsB (Take 1)", "RbsB (Take 2)", "RbsB (Take 3)", "RbsB (Take 4)", "RbsB (Take 5)"]:
            plt.plot(data['residue_numbers'], data['rmsf_values'], label=label, alpha=0.7)# + protein_idx * 2, label=label, alpha=0.7) for waterfall effect
      ######see for waterfall effect previous line
        #############################################################################################################################################################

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
    get_save_path_and_save_plot(plt, rootpath, rmsf_results_path=directory, plot_destination_root= destination_root_path, plot_name= "RMSF__FkpA_across_takes_2")

def csv_pandas_SD_saver(dir_csv_filename, csv_column_name, residue_numbers, average_rmsf, std_rmsf):
    if os.path.exists(dir_csv_filename):
        # Load existing DataFrame
        df_rmsf = pd.read_csv(dir_csv_filename)
    else:
        # Create a new DataFrame if the CSV file doesn't exist
        df_rmsf = pd.DataFrame(columns=['Residue_Number', 'Average_RMSF', 'SD_RMSF'])

    # Append new data to the DataFrame
    df_new_data = pd.DataFrame({f'{csv_column_name}_Residue_Number': residue_numbers,
                                f'{csv_column_name}_Average_RMSF': average_rmsf,
                                f'{csv_column_name}_SD_RMSF': std_rmsf})

    # Save the DataFrame to the CSV file
    df_rmsf = pd.concat([df_rmsf, df_new_data], axis=1)
    df_rmsf.to_csv(dir_csv_filename, index=False)

def plot_averaged_rmsf(rootpath, directory, destination_root_path, chain_labels):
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

    # Set a larger figure size
    plt.figure(figsize=(6, 4))  # Adjust the values (width, height) as needed

    # Create arrays to store the average and standard deviation (or error) values
    average_rmsf = np.zeros_like(rmsf_data[list(rmsf_data.keys())[0]]['rmsf_values'])
    std_rmsf = np.zeros_like(rmsf_data[list(rmsf_data.keys())[0]]['rmsf_values'])
    # Calculate the average and standard deviation (or error) for each residue position
    for chain_name, data in rmsf_data.items():
        average_rmsf += data['rmsf_values']
    # Calculate the average
    average_rmsf /= len(rmsf_data)
    # Calculate the standard deviation (or error)
    for chain_name, data in rmsf_data.items():
        std_rmsf += (data['rmsf_values'] - average_rmsf) ** 2
    std_rmsf = np.sqrt(std_rmsf / len(rmsf_data))
#######Change column name prefix!! ########################################################and csv name####
    csv_pandas_SD_saver(dir_csv_filename="/home/akv16273/Desktop/SpeA_RMSF_averages.csv", csv_column_name="M2PW_303K",
                        residue_numbers=data['residue_numbers'], average_rmsf=average_rmsf, std_rmsf=std_rmsf)
#####################################################
    # Plot the average RMSF with error bars
    plt.fill_between(data['residue_numbers'], average_rmsf - std_rmsf, average_rmsf + std_rmsf, color='black', alpha=0.2,
                     label='Error Region', edgecolor=None)
    plt.plot(data['residue_numbers'], average_rmsf, label='Average RMSF', color='black', alpha=0.9)

    # Set labels and title
    plt.xlabel('Residue Number')
    plt.ylabel('RMSF')
    plt.title('Average RMSF with error')

    # Add faint grid
    plt.grid(alpha=0.4)
    # Add legend
    plt.legend()

    # Save plot
    get_save_path_and_save_plot_in_new_folder(plt=plt, rootpath=rootpath, rmsf_results_path=directory, plot_destination_root= destination_root_path,
                                plot_name= "RMSF_averaged__SpeA_across_takes", folder_name="", dpi=600)

def plot_average_rmsf_across_all_from_csv(csv_file):
    y_label = ["Experiment\n", "AMBER", "CHARMM\n", "SIRAH", "Martini 3\n", "Martini 2", "Martini 2\n(PW)"]
    # Read CSV file into a pandas DataFrame
    df = pd.read_csv(csv_file)
    num_columns = int(df.shape[1])
    # Create a 15x661 numpy matrix filled with NaN
    final_matrix = np.full((662, num_columns), np.nan)

    num_columns = int(df.shape[1] /3)
    for j in range(num_columns):
        triplet_df = df.iloc[:, (3*j):(3*j+3)].values
        total_col2 = 0
        total_col3 = 0
        counter_col2 = 0
        counter_col3 = 0
        # Iterate over rows
        for i in range(1, len(triplet_df)):
            old = triplet_df[i - 1, 0]
            new = triplet_df[i , 0]
            if np.isnan(triplet_df[i, 0]) or np.isnan(triplet_df[i, 1]) or np.isnan(triplet_df[i, 2]):
                break  # Exit the loop if "nan" is encountered in the row
            if triplet_df[i, 0] == triplet_df[i - 1, 0]:
                total_col2 += triplet_df[i, 1]
                total_col3 += triplet_df[i, 2]
                counter_col2 += 1
                counter_col3 += 1
            else:
                average_col2 = total_col2 / counter_col2 if counter_col2 != 0 else 0
                average_col3 = total_col3 / counter_col3 if counter_col3 != 0 else 0
                if triplet_df[i, 0] != triplet_df[i - 1, 0] and triplet_df[i, 0]:
                    average_col2 = triplet_df[i - 1, 1]
                    average_col3 =triplet_df[i - 1, 2]
                # Update the corresponding rows in final_matrix
                final_matrix[int(triplet_df[i - 1, 0] - 1), (j * 3):(j * 3 + 3)] = [triplet_df[i, 0]-1, average_col2, average_col3]
                total_col2 = 0
                total_col3 = 0
                counter_col2 = 0
                counter_col3 = 0
        # Handle the last set of values
        average_col2 = total_col2 / counter_col2 if counter_col2 != 0 else 0
        average_col3 = total_col3 / counter_col3 if counter_col3 != 0 else 0
        if triplet_df[-1, 0] != triplet_df[- 2, 0] and triplet_df[i, 0]:
            average_col2 = triplet_df[i - 1, 1]
            average_col3 = triplet_df[i - 1, 2]
        # Update the corresponding rows in final_matrix for the last row of the triplet
        final_matrix[271, (j * 3):(j * 3 + 3)] = [271,average_col2,average_col3]

        ################change last number!!!!####################

###PLOTTING

    # Create subplots
    fig, axs = plt.subplots(num_columns, 1, figsize=(7, 4), sharex=True)
    # Loop through each subplot
    for i in range(num_columns):
        residue_numbers = final_matrix[:, 3 * i]
        averages = final_matrix[:, 3 * i + 1]
        SD = final_matrix[:, 3 * i + 2]
        # Plot the average against residue number for each subplot
        axs[i].plot(residue_numbers, averages, label=f'Subplot {i + 1}')
        axs[i].set_ylabel(y_label[i])
        axs[i].fill_between(residue_numbers, averages - SD, averages + SD, alpha=0.4)

        # Move y-axis labels to the right side
        axs[i].tick_params(axis='y', labelright=True, labelleft=False, right=True)

        # Add grid
        axs[i].yaxis.grid(True, linestyle='-', alpha=0.3)
        if i==0:
            axs[i].set_ylim(0.5, 2)  # Set y-axis limits
            axs[i].set_yticks([1,2])  # Set y-axis ticks
        else:
            axs[i].set_ylim(0, 5)  # Set y-axis limits
            axs[i].set_yticks([0, 2.5])  # Set y-axis ticks

        # Set y-axis tick labels with the Ångström symbol
        y_tick_labels = [f'{tick} $\mathrm{{\AA}}$' for tick in axs[i].get_yticks()]
        axs[i].set_yticklabels(y_tick_labels)

    axs[1].set_yticks([0, 2.5, 5])  # Set y-axis ticks
    # Set y-axis tick labels with the Ångström symbol
    y_tick_labels = [f'{tick} $\mathrm{{\AA}}$' for tick in axs[1].get_yticks()]
    axs[1].set_yticklabels(y_tick_labels)

    # Add vertical background bands to each subplot
    for ax in axs:
        # ax.axvspan(223, 245, color='orange', alpha=0.3)   #SpeA
        # ax.axvspan(381, 481, color='yellow', alpha=0.3)   #SpeA
        # ax.axvspan(40, 49, color='orange', alpha=0.3)   #FkpA
        # ax.axvspan(60, 66, color='yellow', alpha=0.3)  # FkpA
        # ax.axvspan(150, 220, color='darkviolet', alpha=0.3)  # FkpA
        # ax.axvspan(115, 150, color='violet', alpha=0.3, edgecolor = None)  # FkpA
        # ax.axvspan(220, 224, color='violet', alpha=0.3, edgecolor = None)  # FkpA
        ax.axvspan(180, 230, color='orange', alpha=0.3)   #RbsB
        ax.axvspan(42, 100, color='yellow', alpha=0.3)   #RbsB

    # Set common x-axis label
    axs[-1].set_xlabel('Residue Number')

    # Use LaTeX for Å symbol in y-axis labels
    plt.rcParams["axes.formatter.use_mathtext"] = True

    # Title
    #fig.suptitle('Root Mean Square Fluctuation (RMSF) with Standard Deviation (SD) across repeat simulations for force fields', y=0.95)
    # Show the plot
    plt.show()



    #
    # # Save the plot in the same folder as the input CSV file
    # # plt.savefig(csv_file.replace('.csv', '.png'), dpi=600)
    # # print("Plot saved:", csv_file)
    # plt.show()

def plt_dat_files(root_path, destination_root_path, results_folder="rmsf_results"):
    recreate_plots_structure(root_path, destination_root_path, target_name=results_folder)
    subdirectories = find_subdirectories(path = root_path, target_name=results_folder, exclude_path=os.path.join(destination_root_path, "plots"))
    for subdirectory in subdirectories:
        chain_labels = read_protein_names(subdirectory, results_folder)
        plot_rmsf(root_path,directory=subdirectory, destination_root_path = destination_root_path, chain_labels=chain_labels)



# Example usage
if __name__ == "__main__":
    root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure"
    destination_root_path = root_path
    # plt_dat_files(root_path, destination_root_path, results_folder="rmsf_results")

    root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/SpeA_across_takes"
    directory = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/SpeA_across_takes/rmsf_results"
    chain_labels = read_protein_names(root_path, last_folder_name="rmsf_results")
    plot_rmsf(root_path, directory, destination_root_path, chain_labels)
    plot_averaged_rmsf(root_path, directory, destination_root_path, chain_labels)

    # csv_file_path = 'RbsB_RMSF_averages.csv'
    # plot_average_rmsf_across_all_from_csv(csv_file_path)