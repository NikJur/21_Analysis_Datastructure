import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from math import floor

def plot_average_rmsf_across_all_from_csv(csv_file):
    y_label = ["RMSD\n", "AMBER", "CHARMM\n", "SIRAH", "M3\n", "M2", "M2\n(PW)"]
    # Read CSV file into a pandas DataFrame
    df = pd.read_csv(csv_file)
    num_columns = int(df.shape[1])
    # Create a 1000x6 numpy matrix filled with NaN
    final_matrix = np.full((1000, num_columns), np.nan)

    num_columns = int(df.shape[1] / 2)
    for j in range(num_columns):
        doublet_df = df.iloc[:, (2 * j):(2 * j + 2)].values
        number_frames = len(doublet_df[~np.isnan(doublet_df[:, 0])])  # Count non-NaN entries
        iterate = floor(number_frames / 1000)
        for i in range(1000):
            start_index = i * iterate
            end_index = (i + 1) * iterate
            if end_index > number_frames:
                end_index = number_frames
            # Check if there are elements in the slice
            if start_index < end_index:
                final_matrix[i, 2 * j] = (doublet_df[i*iterate, 0])
                final_matrix[i, 2 * j + 1] = (doublet_df[i*iterate, 1])


###PLOTTING

    # Create subplots
    number_plots = 7
    fig, axs = plt.subplots(7, 1, figsize=(7, 4), sharex=True)
    axs[0].plot(range(1000), final_matrix[:, 0], color="gold")
    axs[0].plot(range(1000), final_matrix[:, 1], label="AMBER", color="darkkhaki")
    axs[0].plot(range(1000), final_matrix[:, 2], label="CHARMM", color="green")

    axs[0].legend(loc='lower center', bbox_to_anchor=(0.5, 1.05),
              ncol=2)
    axs[0].set_ylabel(y_label[0])
    # Move y-axis labels to the right side
    axs[0].tick_params(axis='y', labelright=True, labelleft=False, right=True)

    # Add grid
    axs[0].yaxis.grid(True, linestyle='-', alpha=0.3)
    axs[0].set_ylim(0, 8)  # Set y-axis limits
    axs[0].set_yticks([0, 4, 8])  # Set y-axis ticks
    # Set y-axis tick labels with the Ångström symbol
    y_tick_labels = [f'{tick} $\mathrm{{\AA}}$' for tick in axs[0].get_yticks()]
    axs[0].set_yticklabels(y_tick_labels)

    # Loop through each subplot
    for i in range(1,7, 1):
        j=i+1
        averages = final_matrix[:, 2 * j]
        SD = final_matrix[:, 2 * j + 1]
        # Plot the average & SD against time=1000ns
        # axs[i].plot(range(1000), averages, label=f'Subplot {i + 1}')
        axs[i].set_ylabel(y_label[i])
        if i==2:
            axs[i].fill_between(range(1000), averages - SD, averages + SD, alpha=0.4, color="green")
        elif i == 1:
            axs[i].fill_between(range(1000), averages - SD, averages + SD, alpha=0.4, color="darkkhaki")
        else:
            axs[i].fill_between(range(1000), averages - SD, averages + SD, alpha=0.4)

        # Move y-axis labels to the right side
        axs[i].tick_params(axis='y', labelright=True, labelleft=False, right=True)

        # Add grid
        axs[i].yaxis.grid(True, linestyle='-', alpha=0.3)

        if i==2:
            axs[i].plot(range(1000), averages, label=f'Subplot {i + 1}', color="green")
        elif i==1:
            axs[i].plot(range(1000), averages, label=f'Subplot {i + 1}', color="gold")
        else:
            axs[i].plot(range(1000), averages, label=f'Subplot {i + 1}')
        axs[i].set_ylim(0, 8)  # Set y-axis limits
        axs[i].set_yticks([0,4])  # Set y-axis ticks

        # Set y-axis tick labels with the Ångström symbol
        y_tick_labels = [f'{tick} $\mathrm{{\AA}}$' for tick in axs[i].get_yticks()]
        axs[i].set_yticklabels(y_tick_labels)

    # Set common x-axis label
    axs[-1].set_xlabel('Time (ns)')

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
csv_file_path = 'RbsB_RMSD_averages_303K.csv'

# Call the function to create stacked subplots with AMBER data
plot_average_rmsf_across_all_from_csv(csv_file_path)