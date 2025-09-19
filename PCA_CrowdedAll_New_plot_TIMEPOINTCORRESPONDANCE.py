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


def plot_interactive_projection(file_path, limits):
    """
    Generates an interactive plot from a combined dataset where clicking on a point
    prints its replica and timeframe information to the console.

    Args:
        file_path (str): Path to the combined data file (e.g., the 15-replica ACS file).
        limits (tuple): A tuple (xmin, xmax, ymin, ymax) to set axis limits for consistency.
    """
    # --- Data Loading ---
    # Load the data from the specified file, skipping header lines.
    data = []
    try:
        with open(file_path) as f:
            for line in f:
                if line.startswith(('#', '@')) or not line.strip():
                    continue
                values = list(map(float, line.split()))
                if len(values) == 2:
                    data.append(tuple(values))
    except FileNotFoundError:
        print(f"Error: The file was not found at {file_path}")
        return

    data = np.array(data)

    # --- Configuration ---
    # Define parameters based on the expected structure of the combined file.
    points_per_replica = 1000
    # 1. Calculate the number of points that form complete replicas.
    num_complete_points = (len(data) // points_per_replica) * points_per_replica

    # 2. If data is oversized, print a warning and truncate it.
    if len(data) != num_complete_points:
        print(
            f"Warning: Data file has {len(data)} points. Truncating to the last full replica ({num_complete_points} points).")
        data = data[:num_complete_points]
    # --- FIX ENDS HERE ---

    num_replicas = len(data) // points_per_replica

    # Assign colors to different sets of replicas.
    colors = ['olive'] * 5 + ['cyan'] * 5 + ['brown'] * 5
    # Create a flat list of colors, one for each data point.
    point_colors = [colors[i] for i in range(num_replicas) for _ in range(points_per_replica)]

    # --- Plotting Setup ---
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.set_title("Interactive PCA Projection - Click on a point", fontsize=16)

    # Plot all points in a single call and enable the 'picker' attribute.
    # The picker argument allows matplotlib to detect clicks on artists.
    # A value of 5 means clicks within a 5-point radius of a point will be registered.
    ax.scatter(data[:, 0], data[:, 1], c=point_colors, alpha=0.7, s=12, picker=5)

    # --- Event Handler Function ---
    def on_pick(event):
        """
        This function is triggered when a data point is clicked on the plot.
        It calculates and prints the replica and timeframe for the selected point.
        """
        # The 'ind' attribute of the event contains the index/indices of the picked point(s).
        # We only consider the first point if multiple are selected.
        point_index = event.ind[0]

        # Calculate the replica and frame number using the formulas.
        replica_number = (point_index // points_per_replica) + 1  # +1 for 1-based numbering
        frame_number = (point_index % points_per_replica) + 1  # +1 for 1-based numbering

        # Get the coordinates of the clicked point from the data array.
        x_coord, y_coord = data[point_index]

        # Print the detailed information to the console.
        print(f"--- Point Information ---")
        print(f"  Coordinates (PC1, PC2): ({x_coord:.3f}, {y_coord:.3f})")
        print(f"  Data Array Index: {point_index}")
        print(f"  Replica Number: {replica_number}")
        print(f"  Timeframe: {frame_number}")
        print("-" * 25)

        return None

    # Connect the 'pick_event' to our on_pick function.
    fig.canvas.mpl_connect('pick_event', on_pick)

    # --- Formatting ---
    xmin, xmax, ymin, ymax = limits
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_xlabel("PC1 (nm)", fontsize=18)
    ax.set_ylabel("PC2 (nm)", fontsize=18)
    ax.tick_params(axis='both', which='major', labelsize=16)
    ax.grid(True)

    # Add a legend for clarity.
    amber_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='olive', markersize=10, label="AMBER")
    charmm_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='cyan', markersize=10, label="CHARMM")
    sirah_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='brown', markersize=10, label="SIRAH")
    ax.legend(handles=[amber_patch, charmm_patch, sirah_patch], loc='upper right', fontsize=12)

    # Display the interactive plot.
    plt.show()

    return None


if __name__ == "__main__":
    # --- Configuration ---
    base_path = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA'

    # 1. DEFINE FILES FOR THE GRID PLOT
    file_information = {
        "AMBER": os.path.join(base_path, 'AMBER/RbsB_proj.xvg'),
        "CHARMM": os.path.join(base_path, 'CHARMM/RbsB_proj.xvg'),
        "SIRAH hybrid": os.path.join(base_path, 'SIRAH/RbsB_proj.xvg'),
        "M3": os.path.join(base_path, 'M3/RbsB_proj.xvg'),
        "M2": os.path.join(base_path, 'M2/RbsB_proj.xvg'),
        "M2PW": os.path.join(base_path, 'M2PW/RbsB_proj.xvg')
    }

    # 2. CALCULATE GLOBAL LIMITS AND PRE-LOAD DATA
    print("Calculating global axis limits from grid data...")
    all_data_for_grid, global_limits = get_data_and_global_limits(file_information)
    print(
        f"Global limits determined: X={global_limits[0]:.2f}-{global_limits[1]:.2f}, Y={global_limits[2]:.2f}-{global_limits[3]:.2f}")

    # 3. GENERATE AND SAVE THE 2x3 GRID PLOT
    print("\nGenerating 2x3 grid plot...")
    plot_projection_grid(all_data_for_grid, global_limits, save_fig=True, save_name="Projection_Grid.png")

    # 4. GENERATE AND SAVE THE COMBINED M3 PLOT
    print("\nGenerating combined M3 plot...")
    combined_plot_path_M3 = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/M3_M3edited_comp/RbsB_proj.xvg'
    plot_2dproj_combined2(combined_plot_path_M3, limits=global_limits, save_fig=True,
                          save_name="M3_Combined_Projection.png")

    # 5. GENERATE AND SAVE THE AMBER/CHARMM/SIRAH PLOT
    print("\nGenerating combined AMBER/CHARMM/SIRAH plot...")
    # !! IMPORTANT: Please update this path to your combined AMBER/CHARMM/SIRAH data file. !!
    combined_plot_path_ACS = os.path.join(base_path, 'AMBER_CHARMM_comp/AMBERCHARMMSIRAH_RbsB_proj.xvg')
    # Set save_fig=True to save the plot.
    plot_2dproj_combined3(combined_plot_path_ACS, limits=global_limits, save_fig=True,
                          save_name="ACS_Combined_Projection.png")

    print("\nAll plots generated successfully. ✅")

    # 6. GENERATE AND DISPLAY THE INTERACTIVE AMBER/CHARMM/SIRAH PLOT
    print("\nLaunching interactive AMBER/CHARMM/SIRAH plot...")
    print("Click on any point in the plot to see its replica and timeframe.")
    combined_plot_path_ACS = os.path.join(base_path, 'AMBER_CHARMM_comp/AMBERCHARMMSIRAH_RbsB_proj.xvg')

    # Call the new interactive function
    plot_interactive_projection(combined_plot_path_ACS, limits=global_limits)

    # 7. GENERATE AND DISPLAY THE INTERACTIVE M3/M3EN PLOT
    print("\nLaunching interactive M3/M3EN plot...")
    print("Click on any point in the plot to see its replica and timeframe.")
    combined_plot_path_ACS = os.path.join(base_path, 'M3_M3edited_comp/RbsB_proj.xvg')

    # Call the new interactive function
    plot_interactive_projection(combined_plot_path_ACS, limits=global_limits)

    print("\nInteractive session finished. ✅")