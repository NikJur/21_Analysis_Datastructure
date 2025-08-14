import os
import matplotlib.pyplot as plt
import numpy as np
import yaml
import pandas as pd


def plot_average_rmsf_across_all_from_csv(csv_file):
    """
    Processes a CSV file containing Root Mean Square Fluctuation (RMSF) data,
    calculates averages and standard deviations for residue groups, and generates
    a multi-panel plot visualizing the results with specific residue ranges highlighted.
    The y-axis is presented in nanometers (nm).

    The input CSV is expected to have data organized in triplets of columns,
    where each triplet represents (Residue Number, RMSF, Standard Deviation).

    Args:
        csv_file (str): The file path for the input CSV file.
    """
    y_label = ["Experimental", "AMBER", "CHARMM", "SIRAH hybrid", "M3", "M2", "M2 (PW)"]
    # Read CSV file into a pandas DataFrame
    df = pd.read_csv(csv_file)
    num_columns = int(df.shape[1])
    # Create a numpy matrix to store the processed data, assuming max residue number is less than 662
    final_matrix = np.full((662, num_columns), np.nan)

    num_data_sets = int(df.shape[1] / 3)
    # Process each data set (triplet of columns)
    for j in range(num_data_sets):
        # Select the three columns for the current dataset and remove rows with any NaN values
        triplet_df = df.iloc[:, (3 * j):(3 * j + 3)].dropna().values
        if triplet_df.size == 0:
            continue  # Skip if the dataset is empty after dropping NaNs

        # Initialize variables for the first residue group
        current_res_num = triplet_df[0, 0]
        total_col2 = 0
        total_col3 = 0
        count = 0

        # Iterate through each row of the dataset
        for i in range(len(triplet_df)):
            res_num = triplet_df[i, 0]

            if res_num == current_res_num:
                # If the residue number is the same, accumulate values
                total_col2 += triplet_df[i, 1]
                total_col3 += triplet_df[i, 2]
                count += 1
            else:
                # When the residue number changes, calculate and store the average for the previous group
                if count > 0:
                    avg_col2 = total_col2 / count
                    avg_col3 = total_col3 / count
                    final_matrix[int(current_res_num - 1), (j * 3):(j * 3 + 3)] = [current_res_num, avg_col2, avg_col3]

                # Reset for the new residue group
                current_res_num = res_num
                total_col2 = triplet_df[i, 1]
                total_col3 = triplet_df[i, 2]
                count = 1

        # Process the very last residue group after the loop finishes
        if count > 0:
            avg_col2 = total_col2 / count
            avg_col3 = total_col3 / count
            final_matrix[int(current_res_num - 1), (j * 3):(j * 3 + 3)] = [current_res_num, avg_col2, avg_col3]

    ### PLOTTING

    # Create subplots, using constrained_layout to prevent labels from overlapping
    fig, axs = plt.subplots(num_data_sets, 1, figsize=(7, 4), sharex=True, constrained_layout=True)
    # Loop through each subplot
    for i in range(num_data_sets):
        residue_numbers = final_matrix[:, 3 * i]
        # Convert averages and SD from Angstroms to nanometers for plotting
        averages_nm = final_matrix[:, 3 * i + 1] / 10
        SD_nm = final_matrix[:, 3 * i + 2] / 10

        # Plot the average against residue number, with the curve in black
        axs[i].plot(residue_numbers, averages_nm, color='black', linewidth=0.8, label=f'Subplot {i + 1}')

        # --- NEWLY ADDED LINE TO PLOT STANDARD DEVIATION ---
        # This function shades the area between the average minus SD and the average plus SD.
        axs[i].fill_between(residue_numbers, averages_nm - SD_nm, averages_nm + SD_nm, color='gray', alpha=0.4, label='Standard Deviation')

        # Set y-label to be horizontal
        axs[i].set_ylabel(y_label[i], rotation=0, ha='right', va='center', labelpad=10)

        # Move y-axis labels to the right side and hide the y-axis line/ticks themselves
        axs[i].tick_params(axis='y', labelright=True, labelleft=False, right=True)

        # Add grid
        axs[i].yaxis.grid(True, linestyle='-', alpha=0.3)

        # Set y-axis limits and ticks in nanometers
        if i == 0:
            axs[i].set_ylim(0, 0.5)
            axs[i].set_yticks([0, 0.25, 0.5])
        else:
            axs[i].set_ylim(0, 0.5)
            axs[i].set_yticks([0, 0.25])

        # Set y-axis tick labels with the 'nm' unit for every subplot
        y_tick_labels = [f'{tick:.2f} nm' for tick in axs[i].get_yticks()]
        axs[i].set_yticklabels(y_tick_labels)

    # Add vertical background bands to each subplot based on new specifications
    for ax in axs:
        # Blue sections
        ax.axvspan(98, 108, color='blue', alpha=0.7)
        ax.axvspan(229, 239, color='blue', alpha=0.7)
        ax.axvspan(260, 270, color='blue', alpha=0.7)
        # Dodgerblue sections
        ax.axvspan(0, 97, color='dodgerblue', alpha=0.3)
        ax.axvspan(240, 259, color='dodgerblue', alpha=0.3)
        # Cyan section
        ax.axvspan(109, 228, color='cyan', alpha=0.3)

    # Set common x-axis label
    axs[-1].set_xlabel('Residue Number')

    # Show the plot
    plt.show()


# Example usage:
# Ensure you have a file named 'RbsB_RMSF_averages.csv' in the same directory.
csv_file_path = 'RbsB_RMSF_averages.csv'
if os.path.exists(csv_file_path):
    plot_average_rmsf_across_all_from_csv(csv_file_path)
else:
    print(f"Error: Input file not found at '{csv_file_path}'")