import pandas as pd
import matplotlib.pyplot as plt
import numpy as np


def plot_average_rmsf_across_all_from_csv(csv_file):
    y_label = ["XRC\n", "AMBER", "CHARMM\n", "SIRAH", "M3\n", "M2", "M2\n(PW)"]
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
        final_matrix[245, (j * 3):(j * 3 + 3)] = [245,average_col2,average_col3]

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
            axs[i].set_ylim(0, 5)  # Set y-axis limits
            axs[i].set_yticks([0,2.5, 5])  # Set y-axis ticks
        else:
            axs[i].set_ylim(0, 20)  # Set y-axis limits
            axs[i].set_yticks([0, 10])  # Set y-axis ticks

        # Set y-axis tick labels with the Ångström symbol
        y_tick_labels = [f'{tick} $\mathrm{{\AA}}$' for tick in axs[i].get_yticks()]
        axs[i].set_yticklabels(y_tick_labels)

    axs[1].set_yticks([0,10])  # Set y-axis ticks
    # Set y-axis tick labels with the Ångström symbol
    y_tick_labels = [f'{tick} $\mathrm{{\AA}}$' for tick in axs[1].get_yticks()]
    axs[1].set_yticklabels(y_tick_labels)

    # Add vertical background bands to each subplot
    for ax in axs:
        # ax.axvspan(223, 245, color='orange', alpha=0.3)   #SpeA
        # ax.axvspan(381, 481, color='yellow', alpha=0.3)   #SpeA
        ax.axvspan(40, 49, color='orange', alpha=0.3)   #FkpA
        ax.axvspan(60, 66, color='yellow', alpha=0.3)  # FkpA
        ax.axvspan(150, 220, color='darkviolet', alpha=0.3)  # FkpA
        ax.axvspan(115, 150, color='violet', alpha=0.3, edgecolor = None)  # FkpA
        ax.axvspan(220, 224, color='violet', alpha=0.3, edgecolor = None)  # FkpA
        # ax.axvspan(180, 230, color='orange', alpha=0.3)   #RbsB
        # ax.axvspan(42, 100, color='yellow', alpha=0.3)   #RbsB
        # ax.axvspan(130, 135, color='violet', alpha=0.3)   #RbsB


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


# Specify your CSV file path
csv_file_path = 'FkpA_RMSF_averages.csv'

# Call the function to create stacked subplots with AMBER data
plot_average_rmsf_across_all_from_csv(csv_file_path)