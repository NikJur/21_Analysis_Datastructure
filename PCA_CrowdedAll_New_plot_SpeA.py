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

    # Iterate through all files intended for the grid to find the overall limits
    for title, path in file_info.items():
        data = []
        try:
            with open(path) as f:
                for line in f:
                    if line.startswith(('#', '@')):
                        continue
                    # Ensure lines have valid data before processing
                    values = list(map(float, line.split()))
                    if len(values) == 2:
                        data.append(tuple(values))
        except FileNotFoundError:
            print(f"Warning: File not found at {path}. It will be skipped for limit calculation.")
            all_data[title] = None  # Mark as not found
            continue

        if not data:
            all_data[title] = []  # Mark as empty
            continue

        all_data[title] = data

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
    Each replica within the data is assigned a different color.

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
    ax.set_title(title, fontsize=20)
    ax.grid(True)
    ax.set_xlabel("PC1 (nm)", fontsize=18)
    ax.set_ylabel("PC2 (nm)", fontsize=18)
    ax.tick_params(axis='both', which='major', labelsize=16)


def plot_projection_grid(all_data, limits, save_fig=True, save_name="2d_projection_grid.png"):
    """
    Creates a 2x3 grid of 2D projection plots with shared axis limits.

    Args:
        all_data (dict): A dictionary of pre-loaded data for plotting.
        limits (tuple): A tuple (xmin, xmax, ymin, ymax) for axis limits.
        save_fig (bool): If True, saves the figure to a file. If False, displays it.
        save_name (str): The filename for the saved figure.
    """
    xmin, xmax, ymin, ymax = limits

    # --- Create Figure and Subplot Grid ---
    fig, axs = plt.subplots(2, 3, figsize=(12, 7), constrained_layout=True)
    axs = axs.flatten()

    # --- Set shared axis limits for all subplots ---
    plt.setp(axs, xlim=(xmin, xmax), ylim=(ymin, ymax))

    # --- Populate Subplots ---
    for i, title in enumerate(all_data.keys()):
        if i < len(axs):
            plot_single_projection(axs[i], all_data[title], title)

    # Hide any unused subplots
    for i in range(len(all_data), len(axs)):
        axs[i].set_visible(False)

    # --- Save or Display the Figure ---
    if save_fig:
        plt.savefig(save_name, dpi=600, bbox_inches='tight')
        print(f"Figure saved as {save_name}")
        plt.close(fig)
    else:
        plt.show()

    return None


def plot_2dproj_combined2(file_path, limits, save_fig=True, save_name=None, save_dir=None):
    """
    Plots a combined dataset of 10 replicas on a single figure, using predefined axis limits.
    Replicas 1-5 are magenta (M3), and 6-10 are black (M3_edited).

    Args:
        file_path (str): Path to the combined data file.
        limits (tuple): A tuple (xmin, xmax, ymin, ymax) to set axis limits.
        save_fig (bool): If True, saves the figure. If False, displays it.
        save_name (str): Filename for the saved plot.
        save_dir (str): Directory to save the plot in.
    """
    data = []
    with open(file_path) as f:
        for line in f:
            if line.startswith(('#', '@')) or not line.strip():
                continue
            values = list(map(float, line.split()))
            if len(values) == 2:
                data.append(tuple(values))

    # --- Data Validation ---
    total_points = len(data)
    points_per_replica = 1000
    num_replicas = 10
    expected_points = points_per_replica * num_replicas
    if total_points < expected_points:
        raise ValueError(f"Not enough data points in {file_path}: expected {expected_points}, got {total_points}.")

    # --- Plotting Setup ---
    colors = ['magenta'] * 5 + ['black'] * 5
    plt.figure(figsize=(6, 5))

    # --- Plotting Loop ---
    for i in range(num_replicas):
        start_index = i * points_per_replica
        end_index = start_index + points_per_replica
        replica_data = data[start_index:end_index]
        x, y = zip(*replica_data)
        plt.scatter(x, y, color=colors[i], alpha=0.6, s=10)

    # --- Formatting ---
    plt.xlabel("PC1 (nm)", fontsize=18)
    plt.ylabel("PC2 (nm)", fontsize=18)
    plt.tick_params(axis='both', which='major', labelsize=16)
    plt.grid(True)

    # Set axis limits to match the grid plot
    xmin, xmax, ymin, ymax = limits
    plt.xlim(xmin, xmax)
    plt.ylim(ymin, ymax)

    # Create the custom legend
    m3_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='magenta', markersize=10, label="M3")
    m3_edited_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='black', markersize=10,
                                 label="M3 (edited network)")
    # plt.legend(handles=[m3_patch, m3_edited_patch], loc='upper right', fontsize=12)

    # --- Save or Display ---
    if save_fig:
        if save_name is None:
            save_name = "2dProjection_combined.png"
        save_path = os.path.join(save_dir, save_name) if save_dir else save_name
        plt.savefig(save_path, dpi=600, bbox_inches='tight')
        print(f"Figure saved as {save_path}")
        plt.close()
    else:
        plt.show()

    return None


def plot_2dproj_combined3(file_path, limits, save_fig=True, save_name=None, save_dir=None):
    """
    Plots a combined dataset of 15 replicas (AMBER, CHARMM, SIRAH) on a single figure.
    Uses predefined axis limits for consistency.

    Args:
        file_path (str): Path to the combined data file.
        limits (tuple): A tuple (xmin, xmax, ymin, ymax) to set axis limits.
        save_fig (bool): If True, saves the figure. If False, displays it.
        save_name (str): Filename for the saved plot.
        save_dir (str): Directory to save the plot in.
    """
    data = []
    with open(file_path) as f:
        for line in f:
            if line.startswith(('#', '@')) or not line.strip():
                continue
            values = list(map(float, line.split()))
            if len(values) == 2:
                data.append(tuple(values))

    # --- Data Validation ---
    data = np.array(data)
    total_points = len(data)
    points_per_replica = 1000
    num_replicas = 15
    expected_points = points_per_replica * num_replicas
    if total_points < expected_points:
        raise ValueError(f"Not enough data points in {file_path}: expected {expected_points}, got {total_points}.")

    # --- Plotting Setup ---
    colors = ['olive'] * 5 + ['cyan'] * 5 + ['brown'] * 5
    fig, ax = plt.subplots(figsize=(6, 5))

    # --- Plotting Loop ---
    for i in range(num_replicas):
        start_index = i * points_per_replica
        end_index = start_index + points_per_replica
        replica_data = data[start_index:end_index]
        # Plot with larger data points
        ax.scatter(replica_data[:, 0], replica_data[:, 1], color=colors[i], alpha=0.6, s=10)

    # --- Formatting ---
    ax.set_xlabel("PC1 (nm)", fontsize=18)
    ax.set_ylabel("PC2 (nm)", fontsize=18)
    ax.tick_params(axis='both', which='major', labelsize=16)
    ax.grid(True)

    # Set axis limits to match the grid plot
    xmin, xmax, ymin, ymax = limits
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)

    # Create the custom legend
    amber_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='olive', markersize=10, label="AMBER")
    charmm_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='cyan', markersize=10, label="CHARMM")
    sirah_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='brown', markersize=10, label="SIRAH")
    # ax.legend(handles=[amber_patch, charmm_patch, sirah_patch], loc='upper right', fontsize=12)

    # --- Save or Display ---
    if save_fig:
        if save_name is None:
            save_name = "2dProjection_ACS_combined.png"
        save_path = os.path.join(save_dir, save_name) if save_dir else save_name
        plt.savefig(save_path, dpi=600, bbox_inches='tight')
        print(f"Figure saved as {save_path}")
        plt.close()
    else:
        plt.show()

    return None


if __name__ == "__main__":
    # --- Configuration ---
    # Define the base path where the PCA data directories are located.
    base_path = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA'

    # Define the target protein name. This variable is used to build file paths dynamically.
    protein_name = "SpeA"

    # 1. DEFINE FILES FOR THE GRID PLOT
    # This dictionary maps the desired subplot titles to their corresponding data files.
    # f-strings are used to insert the protein_name into the file paths.
    file_information = {
        "AMBER": os.path.join(base_path, f'AMBER/{protein_name}_proj.xvg'),
        "CHARMM": os.path.join(base_path, f'CHARMM/{protein_name}_proj.xvg'),
        "SIRAH hybrid": os.path.join(base_path, f'SIRAH/{protein_name}_proj.xvg'),
        "M3": os.path.join(base_path, f'M3/{protein_name}_proj.xvg'),
        "M2": os.path.join(base_path, f'M2/{protein_name}_proj.xvg'),
        "M2PW": os.path.join(base_path, f'M2PW/{protein_name}_proj.xvg')
    }

    # 2. CALCULATE GLOBAL LIMITS AND PRE-LOAD DATA
    # This step ensures all plots share the same axis limits for consistent comparison.
    print(f"Calculating global axis limits for {protein_name} from grid data...")
    all_data_for_grid, global_limits = get_data_and_global_limits(file_information)
    print(
        f"Global limits determined: X={global_limits[0]:.2f}-{global_limits[1]:.2f}, Y={global_limits[2]:.2f}-{global_limits[3]:.2f}")

    # 3. GENERATE AND SAVE THE 2x3 GRID PLOT
    # The grid plot visualizes the projections from different force fields individually.
    print(f"\nGenerating 2x3 grid plot for {protein_name}...")
    grid_save_name = f"{protein_name}_Projection_Grid.png"
    plot_projection_grid(all_data_for_grid, global_limits, save_fig=True, save_name=grid_save_name)

    # 4. GENERATE AND SAVE THE AMBER/CHARMM/SIRAH PLOT
    # This plot combines data from the three specified force fields onto a single figure.
    print(f"\nGenerating combined AMBER/CHARMM/SIRAH plot for {protein_name}...")
    combined_plot_path_ACS = os.path.join(base_path, f'AMBER_CHARMM_comp/AMBERCHARMMSIRAH_{protein_name}_proj.xvg')
    acs_save_name = f"{protein_name}_ACS_Combined_Projection.png"

    # The plot is generated using the global limits calculated from the grid data.
    plot_2dproj_combined3(combined_plot_path_ACS, limits=global_limits, save_fig=False,
                          save_name=acs_save_name)
    # plot_2dproj_combined3(combined_plot_path_ACS, limits=(-55, 55, -40, 40), save_fig=True,
    #                       save_name=acs_save_name)   ###FkpA   #        limits (tuple): A tuple (xmin, xmax, ymin, ymax) to set axis limits.
    plot_2dproj_combined3(combined_plot_path_ACS, limits=(-40, 40, -30, 30), save_fig=True,
                          save_name=acs_save_name)   ###SpeA   #        limits (tuple): A tuple (xmin, xmax, ymin, ymax) to set axis limits.
    print("\nAll plots generated successfully. ✅")