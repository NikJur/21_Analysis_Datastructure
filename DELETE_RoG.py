import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from math import floor

def plot_average_RoG_across_all_from_csv(csv_file):
    y_label = ["AMBER", "CHARMM\n", "SIRAH", "M3\n", "M2", "M2\n(PW)"]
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
    number_plots = 6
    fig, axs = plt.subplots(6, 1, figsize=(7, 4), sharex=True)

    # Loop through each subplot
    for j in range(6):
        averages = final_matrix[:, 2 * j]
        SD = final_matrix[:, 2 * j + 1]
        # Plot the average & SD against time=1000ns
        axs[j].plot(range(1000), averages, label=f'Subplot {j + 1}')
        axs[j].set_ylabel(y_label[j])
        axs[j].fill_between(range(1000), averages - SD, averages + SD, alpha=0.4)

        # Move y-axis labels to the right side
        axs[j].tick_params(axis='y', labelright=True, labelleft=False, right=True)

        # Add grid
        axs[j].yaxis.grid(True, linestyle='-', alpha=0.3)
        axs[j].set_ylim(18.5, 21.5)  # Set y-axis limits
        axs[j].set_yticks([19,20 ,21])  # Set y-axis ticks

        # Set y-axis tick labels with the Ångström symbol
        y_tick_labels = [f'{tick} $\mathrm{{\AA}}$' for tick in axs[j].get_yticks()]
        axs[j].set_yticklabels(y_tick_labels)

    # Set common x-axis label
    axs[-1].set_xlabel('Time (ns)')

    # Use LaTeX for Å symbol in y-axis labels
    plt.rcParams["axes.formatter.use_mathtext"] = True

    # Show the plot
    plt.show()


# Specify your CSV file path
csv_file_path = 'RbsB_RoG_averages.csv'

# Call the function to create stacked subplots with AMBER data
plot_average_RoG_across_all_from_csv(csv_file_path)