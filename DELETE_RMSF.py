import pandas as pd
import matplotlib.pyplot as plt
import numpy as np


def plot_average_rmsf_across_all_from_csv(csv_file):
    y_label = ["XRC\n", "AMBER", "CHARMM\n", "SIRAH", "M3\n", "M2", "M2\n(PW)"]
    # Read CSV file into a pandas DataFrame
    df = pd.read_csv(csv_file)
    num_columns = int(df.shape[1])
    protein_length = 271         # SpeA = 661, RbsB = 271, FkpA = 245
    # Create a 15x661 numpy matrix filled with NaN
    final_matrix = np.full((protein_length, num_columns), np.nan)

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
                    average_col3 = triplet_df[i - 1, 2]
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
        # #Update the corresponding rows in final_matrix for the last row of the triplet
        final_matrix[protein_length-1, (j * 3):(j * 3 + 3)] = [protein_length,average_col2,average_col3]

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
        axs[i].plot(residue_numbers, averages, label=f'Subplot {i + 1}', color="black")
        axs[i].set_ylabel(y_label[i])
        axs[i].fill_between(residue_numbers, averages - SD, averages + SD, alpha=0.4, color="black")

        # Move y-axis labels to the right side
        axs[i].tick_params(axis='y', labelright=True, labelleft=False, right=True)

        # Add grid
        axs[i].yaxis.grid(True, linestyle='-', alpha=0.3)
        if i==0:
            axs[i].set_ylim(0, 5)  # Set y-axis limits
            axs[i].set_yticks([0,2.5, 5])  # Set y-axis ticks
        else:
            axs[i].set_ylim(0, 5)  # Set y-axis limits
            axs[i].set_yticks([0, 2.5])  # Set y-axis ticks

        # Set y-axis tick labels with the Ångström symbol
        y_tick_labels = [f'{tick} $\mathrm{{\AA}}$' for tick in axs[i].get_yticks()]
        axs[i].set_yticklabels(y_tick_labels)

    # axs[1].set_yticks([0, 5])  # Set y-axis ticks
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
        # ax.axvspan(180, 230, color='orange', alpha=0.3)   #RbsB
        # ax.axvspan(42, 100, color='yellow', alpha=0.3)   #RbsB
        # ax.axvspan(130, 135, color='violet', alpha=0.3)   #RbsB
        ####################### topology structures in green: HELIX ##############
        ax.axvspan(14, 30, color='green', alpha=0.3)   #RbsB
        ax.axvspan(43, 55, color='green', alpha=0.3)   #RbsB
        ax.axvspan(70, 81, color='green', alpha=0.3)   #RbsB
        ax.axvspan(105, 120, color='green', alpha=0.3)   #RbsB
        ax.axvspan(136, 151, color='green', alpha=0.3)  # RbsB
        ax.axvspan(166, 179, color='green', alpha=0.3)  # RbsB
        ax.axvspan(191, 204, color='green', alpha=0.3)  # RbsB
        ax.axvspan(218, 225, color='green', alpha=0.3)  # RbsB
        ax.axvspan(237, 252, color='green', alpha=0.3)  # RbsB
        ######################## topology structures in purple: SHEET ##############
        ax.axvspan(3, 8, color='purple', alpha=0.2)  # RbsB
        ax.axvspan(33, 38, color='purple', alpha=0.2)  # RbsB
        ax.axvspan(60, 63, color='purple', alpha=0.2)  # RbsB
        ax.axvspan(84, 88, color='purple', alpha=0.2)  # RbsB
        ax.axvspan(99, 101, color='purple', alpha=0.2)  # RbsB
        ax.axvspan(125, 130, color='purple', alpha=0.2)  # RbsB
        ax.axvspan(155, 161, color='purple', alpha=0.2)  # RbsB
        ax.axvspan(185, 188, color='purple', alpha=0.2)  # RbsB
        ax.axvspan(210, 212, color='purple', alpha=0.2)  # RbsB
        ax.axvspan(232, 234, color='purple', alpha=0.2)  # RbsB
        ax.axvspan(266, 268, color='purple', alpha=0.2)  # RbsB
        # ######################## topology structures in green: HELIX ##############
        # ax.axvspan(40, 45, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(72, 82, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(92, 115, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(127, 129, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(131, 140, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(151, 163, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(176, 189, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(199, 213, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(246, 260, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(279, 299, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(331, 351, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(361, 367, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(395, 409, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(416, 437, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(441, 463, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(467, 480, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(490, 501, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(569, 573, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(605, 613, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(616, 632, color='green', alpha=0.3)   # SpeA
        # ax.axvspan(634, 650, color='green', alpha=0.3)   # SpeA
        # ######################## topology structures in purple: SHEET ##############
        # ax.axvspan(49, 51, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(57, 59, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(70, 71, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(88, 91, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(120, 125, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(145, 149, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(168, 171, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(192, 197, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(219, 222, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(266, 270, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(306, 308, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(356, 359, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(370, 380, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(483, 487, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(507, 509, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(519, 525, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(537, 539, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(542, 544, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(547, 549, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(559, 562, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(583, 589, color='purple', alpha=0.2)  # SpeA
        # ax.axvspan(595, 601, color='purple', alpha=0.2)  # SpeA
        # ####################### topology structures in green: HELIX ##############
        # ax.axvspan(18, 44, color='green', alpha=0.3)   # FkpA
        # ax.axvspan(50, 63, color='green', alpha=0.3)   # FkpA
        # ax.axvspan(69, 112, color='green', alpha=0.3)   # FkpA
        # ax.axvspan(158, 163, color='green', alpha=0.3)   # FkpA
        # ax.axvspan(174, 182, color='green', alpha=0.3)   # FkpA
        # ax.axvspan(195, 199, color='green', alpha=0.3)   # FkpA
        # # ######################## topology structures in purple: SHEET ##############
        # ax.axvspan(116, 118, color='purple', alpha=0.2)  # FkpA
        # ax.axvspan(124, 129, color='purple', alpha=0.2)  # FkpA
        # ax.axvspan(189, 194, color='purple', alpha=0.2)  # FkpA
        # ax.axvspan(214, 224, color='purple', alpha=0.2)  # FkpA
        # ax.axvspan(141, 150, color='purple', alpha=0.2)  # FkpA
        # ax.axvspan(166, 169, color='purple', alpha=0.2)  # FkpA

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
csv_file_path = 'RbsB_RMSF_averages.csv'

# Call the function to create stacked subplots with AMBER data
plot_average_rmsf_across_all_from_csv(csv_file_path)