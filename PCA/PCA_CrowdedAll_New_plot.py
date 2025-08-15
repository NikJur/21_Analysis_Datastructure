import matplotlib.pyplot as plt
import os
import numpy as np


def get_data_and_global_limits(file_info):
    """
    Reads data from all specified files to determine the global axis limits required
    to encompass all data points across all plots.

    Args:
        file_info (dict): Dictionary mapping subplot titles to file paths.

    Returns:
        tuple: A tuple containing:
            - all_data (dict): A dictionary where keys are titles and values are the loaded data.
            - limits (tuple): A tuple of (xmin, xmax, ymin, ymax) for the global limits.
    """
    all_data = {}
    global_xmin, global_xmax = float('inf'), float('-inf')
    global_ymin, global_ymax = float('inf'), float('-inf')

    for title, path in file_info.items():
        data = []
        try:
            with open(path) as f:
                for line in f:
                    if line.startswith(('#', '@')):
                        continue
                    data.append(list(map(float, line.split())))
        except FileNotFoundError:
            print(f"Warning: File not found at {path}. It will be skipped for limit calculation.")
            all_data[title] = None  # Mark as not found
            continue

        if not data:
            all_data[title] = []  # Mark as empty
            continue

        all_data[title] = [tuple(point) for point in data]

        # Unzip data to get x and y columns
        x, y = zip(*all_data[title])

        # Update global limits
        global_xmin = min(global_xmin, min(x))
        global_xmax = max(global_xmax, max(x))
        global_ymin = min(global_ymin, min(y))
        global_ymax = max(global_ymax, max(y))

    # Add a small buffer to the limits for better visualization
    x_range = global_xmax - global_xmin
    y_range = global_ymax - global_ymin
    buffer_x = x_range * 0.05
    buffer_y = y_range * 0.05

    limits = (global_xmin - buffer_x, global_xmax + buffer_x,
              global_ymin - buffer_y, global_ymax + buffer_y)

    return all_data, limits


def plot_single_projection(ax, data, title):
    """
    Generates a scatter plot on a provided Matplotlib Axes object from pre-loaded data.
    It assumes the data contains multiple concatenated replicas.

    Args:
        ax (matplotlib.axes.Axes): The Axes object on which to draw the plot.
        data (list): The list of data points (tuples) to plot.
        title (str): The title for the subplot.
    """
    if data is None:
        ax.text(0.5, 0.5, 'Data file not found', horizontalalignment='center', verticalalignment='center',
                transform=ax.transAxes)
        ax.set_title(title, fontsize=14)
        return
    if not data:
        ax.text(0.5, 0.5, 'No data in file', horizontalalignment='center', verticalalignment='center',
                transform=ax.transAxes)
        ax.set_title(title, fontsize=14)
        return

    # --- Plotting Parameters ---
    points_per_replica = 1000
    num_replicas = 5
    colors = ['red', 'green', 'blue', 'purple', 'orange']

    # --- Generate Plot ---
    for i in range(num_replicas):
        start_index = i * points_per_replica
        end_index = start_index + points_per_replica
        replica_data = data[start_index:end_index]

        if replica_data:
            x, y = zip(*replica_data)
            ax.scatter(x, y, color=colors[i], alpha=0.6, s=10)

    # --- Subplot Formatting ---
    # ax.set_title(title, fontsize=20)
    ax.grid(True)
    # Set individual axis labels for each subplot with a larger font
    ax.set_xlabel("PC1 (nm)", fontsize=18)  # <-- MODIFIED LINE
    ax.set_ylabel("PC2 (nm)", fontsize=18)  # <-- MODIFIED LINE
    # Increase the size of the tick labels (the numbers on the axes)
    ax.tick_params(axis='both', which='major', labelsize=16)  # <-- ADDED LINE


def plot_projection_grid(file_info, save_fig=True, save_name="2d_projection_grid.png"):
    """
    Creates a 2x3 grid of 2D projection plots with shared axis limits.

    Args:
        file_info (dict): A dictionary where keys are subplot titles and values are file paths.
        save_fig (bool): If True, saves the figure to a file. If False, displays it.
        save_name (str): The filename for the saved figure.
    """
    # --- Pre-load data and determine global axis limits ---
    all_data, limits = get_data_and_global_limits(file_info)
    xmin, xmax, ymin, ymax = limits

    # --- Create Figure and Subplot Grid ---
    fig, axs = plt.subplots(2, 3, figsize=(12, 7), constrained_layout=True)
    axs = axs.flatten()

    # --- Set shared axis limits for all subplots ---
    plt.setp(axs, xlim=(xmin, xmax), ylim=(ymin, ymax))

    # --- Populate Subplots ---
    for i, title in enumerate(file_info.keys()):
        if i < len(axs):
            # Pass the pre-loaded data to the plotting function
            plot_single_projection(axs[i], all_data[title], title)

    # Hide any unused subplots
    for i in range(len(file_info), len(axs)):
        axs[i].set_visible(False)

    # --- Final Figure Formatting ---
    # fig.suptitle("2D Projection of Trajectories Across Force Fields", fontsize=18, weight='bold')  # <-- MODIFIED LINE

    # --- Save or Display the Figure ---
    if save_fig:
        plt.savefig(save_name, dpi=600, bbox_inches='tight')
        print(f"Figure saved as {save_name}")
        plt.close(fig)
    else:
        plt.show()

    return None


if __name__ == "__main__":
    # --- Configuration ---
    base_path = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA'

    # Dictionary mapping titles to data files.
    # !! IMPORTANT: Please update placeholder paths to match your file locations. !!
    file_information = {
        "AMBER": os.path.join(base_path, 'AMBER/RbsB_proj.xvg'),
        "CHARMM": os.path.join(base_path, 'CHARMM/RbsB_proj.xvg'),  # <-- UPDATE PATH
        "SIRAH hybrid": os.path.join(base_path, 'SIRAH/RbsB_proj.xvg'),
        "M3": os.path.join(base_path, 'M3/RbsB_proj.xvg'),  # <-- UPDATE PATH
        "M2": os.path.join(base_path, 'M2/RbsB_proj.xvg'),  # <-- UPDATE PATH
        "M2PW": os.path.join(base_path, 'M2PW/RbsB_proj.xvg')  # <-- UPDATE PATH
    }

    # --- Execution ---
    plot_projection_grid(file_information, save_fig=True)