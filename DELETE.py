import pandas as pd
import matplotlib.pyplot as plt
import numpy as np


def plot_average_rmsf_across_all_from_csv(csv_file):
    y_label = ["AMBER\n", "CHARMM", "Martini 3\n", "Martini 2", "Martini 2\n(PW)"]
    # Read CSV file into a pandas DataFrame
    df = pd.read_csv(csv_file)

    # Create a 15x661 numpy matrix filled with NaN
    final_matrix = np.full((661, 15), np.nan)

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
        final_matrix[660, (j * 3):(j * 3 + 3)] = [661,average_col2,average_col3]

###PLOTTING

    # Create subplots
    fig, axs = plt.subplots(5, 1, figsize=(7, 4), sharex=True)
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

        axs[i].set_ylim(0, 15)  # Set y-axis limits
        axs[i].set_yticks([0, 5,10])  # Set y-axis ticks

    axs[0].set_yticks([0, 5, 10,15])  # Set y-axis ticks

    # Add vertical background bands to each subplot
    for ax in axs:
        ax.axvspan(223, 245, color='orange', alpha=0.3)
        ax.axvspan(381, 481, color='yellow', alpha=0.3)

    # Set common x-axis label
    axs[-1].set_xlabel('Residue Number')
    # Title
    #fig.suptitle('Root Mean Square Fluctuation (RMSF) with Standard Deviation (SD) across repeat simulations for force fields', y=0.95)
    # Show the plot
    plt.show()



    #
    # # Save the plot in the same folder as the input CSV file
    # # plt.savefig(csv_file.replace('.csv', '.png'), dpi=600)
    # # print("Plot saved:", csv_file)
    # plt.show()


# Specify your CSV file path
csv_file_path = 'SpeA_RMSF_averages.csv'

# Call the function to create stacked subplots with AMBER data
plot_average_rmsf_across_all_from_csv(csv_file_path)