import os
import matplotlib.pyplot as plt
import RMSF_visualizer
import numpy as np
import pandas as pd


def csv_pandas_2col_SD_saver(dir_csv_filename, csv_column_name, average_RoG, std_RoG):
    if os.path.exists(dir_csv_filename):
        # Load existing DataFrame
        df_RoG = pd.read_csv(dir_csv_filename)
    else:
        # Create a new DataFrame if the CSV file doesn't exist
        df_RoG = pd.DataFrame(columns=['Average_RoG', 'SD_RoG'])

    # Append new data to the DataFrame
    df_new_data = pd.DataFrame({f'{csv_column_name}_Average_RoG': average_RoG,
                                f'{csv_column_name}_SD_RoG': std_RoG})

    # Save the DataFrame to the CSV file
    df_RoG = pd.concat([df_RoG, df_new_data], axis=1)
    df_RoG.to_csv(dir_csv_filename, index=False)
def plot_averaged_RoG(rootpath, directory, destination_root_path, chain_labels):
    # Get all files in the directory ending with "_rmsd.dat"
    rmsd_files = [file for file in os.listdir(directory) if file.endswith('_RoG.dat')]
    if not rmsd_files:
        print("No RoG files found in the specified directory.")
        return

    # Create a dictionary to store RMSD data for each chain
    rmsd_data = {}

    # Iterate through RMSD files
    for file_name in rmsd_files:
        chain_name = file_name.split('_')[0]
        file_path = os.path.join(directory, file_name)

        # Load RoG values from the file
        data = np.loadtxt(file_path)
        rmsd_values = data[:]

        rmsd_data[chain_name] = {'RoG_values': rmsd_values}

    # Set a larger figure size
    plt.figure(figsize=(6, 4))  # Adjust the values (width, height) as needed

    # Create arrays to store the average and standard deviation (or error) values
    average_rmsd = np.zeros_like(rmsd_data[list(rmsd_data.keys())[0]]['RoG_values'])
    std_rmsd = np.zeros_like(rmsd_data[list(rmsd_data.keys())[0]]['RoG_values'])
    # Calculate the average and standard deviation (or error) for each residue position
    for chain_name, data in rmsd_data.items():
        average_rmsd += data['RoG_values']
    # Calculate the average
    average_rmsd /= len(rmsd_data)
    # Calculate the standard deviation (or error)
    for chain_name, data in rmsd_data.items():
        std_rmsd += (data['RoG_values'] - average_rmsd) ** 2
    std_rmsd = np.sqrt(std_rmsd / len(rmsd_data))
#######Change column name prefix!! ########################################################and csv name####
    csv_pandas_2col_SD_saver(dir_csv_filename="/home/akv16273/Desktop/FkpA_RoG_averages.csv", csv_column_name="AMBER",
                        average_RoG=average_rmsd, std_RoG=std_rmsd)
#####################################################
    # Plot the average RMSD with error bars
    plt.fill_between(range(0,len(average_rmsd)), average_rmsd - std_rmsd, average_rmsd + std_rmsd, color='black', alpha=0.2,
                     label='Error Region', edgecolor=None)
    plt.plot(average_rmsd, label='Average RoG', color='black', alpha=0.9)
    # Set labels and title
    plt.xlabel('Time (ns)')
    plt.ylabel('RoG')
    plt.title('Average RoG with error')

    # Add faint grid
    plt.grid(alpha=0.4)
    # Add legend
    plt.legend()
    # Save plot
    RMSF_visualizer.get_save_path_and_save_plot_in_new_folder(plt=plt, rootpath=rootpath, rmsf_results_path=directory, plot_destination_root= destination_root_path,
                                plot_name= "RoG_averaged__FkpA_across_takes", folder_name="", dpi=600)


# Example usage
if __name__ == "__main__":
    root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure"
    destination_root_path = root_path

    root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/FkpA_across_takes/"
    directory = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/FkpA_across_takes/RoG_results/"
    chain_labels = RMSF_visualizer.read_protein_names(root_path, last_folder_name="RoG_results")

    plot_averaged_RoG(root_path, directory, destination_root_path, chain_labels)