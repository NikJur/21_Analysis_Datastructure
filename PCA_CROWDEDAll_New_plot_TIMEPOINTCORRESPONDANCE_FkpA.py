import matplotlib.pyplot as plt
import os
import numpy as np


def get_data_and_global_limits(file_info):
    """
    Reads data from all specified files to determine the global axis limits required
    to encompass all data points. This ensures the interactive plot has a consistent
    and complete view of the conformational space.

    Args:
        file_info (dict): A dictionary mapping force field titles to their file paths.

    Returns:
        tuple: A tuple of (xmin, xmax, ymin, ymax) representing the global axis limits.
    """
    global_xmin, global_xmax = float('inf'), float('-inf')
    global_ymin, global_ymax = float('inf'), float('-inf')

    # Iterate through all files to find the overall min/max for x and y axes.
    for title, path in file_info.items():
        data = []
        try:
            with open(path) as f:
                for line in f:
                    # Skip comment or header lines.
                    if line.startswith(('#', '@')):
                        continue
                    values = list(map(float, line.split()))
                    if len(values) == 2:
                        data.append(tuple(values))
        except FileNotFoundError:
            print(f"Warning: File not found at {path}. It will be skipped for limit calculation.")
            continue

        if not data:
            continue

        # Unzip data and update global limits.
        x, y = zip(*data)
        global_xmin = min(global_xmin, min(x))
        global_xmax = max(global_xmax, max(x))
        global_ymin = min(global_ymin, min(y))
        global_ymax = max(global_ymax, max(y))

    # Add a 5% buffer to the limits for better visualization.
    x_range = global_xmax - global_xmin
    y_range = global_ymax - global_ymin
    buffer_x = x_range * 0.05
    buffer_y = y_range * 0.05

    limits = (global_xmin - buffer_x, global_xmax + buffer_x,
              global_ymin - buffer_y, global_ymax + buffer_y)

    return limits


def plot_interactive_projection(file_path, limits, protein_name="Protein"):
    """
    Generates an interactive plot from a combined dataset where clicking on a point
    prints its replica and timeframe information to the console.

    Args:
        file_path (str): Path to the combined data file.
        limits (tuple): A tuple (xmin, xmax, ymin, ymax) to set axis limits for consistency.
        protein_name (str): The name of the protein for the plot title.
    """
    # --- Data Loading ---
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
        print(f"Error: The data file was not found at {file_path}. Cannot create plot.")
        return

    data = np.array(data)
    if data.size == 0:
        print(f"Error: No data loaded from {file_path}. Cannot create plot.")
        return

    # --- FIX STARTS HERE: Handle incomplete trailing data ---
    points_per_replica = 1000
    # Calculate the number of points that form complete replicas.
    num_complete_points = (len(data) // points_per_replica) * points_per_replica

    # If the data file contains extra points, print a warning and truncate it.
    if len(data) != num_complete_points:
        print(f"Warning: Data file contains {len(data)} points, which is not a multiple of {points_per_replica}.")
        print(f"         Truncating data to the last full replica ({num_complete_points} points).")
        data = data[:num_complete_points]
    # --- FIX ENDS HERE ---

    # --- Configuration ---
    num_replicas = len(data) // points_per_replica
    colors = ['olive'] * 5 + ['cyan'] * 5 + ['brown'] * 5  # Colors for AMBER, CHARMM, SIRAH
    point_colors = [colors[i] for i in range(num_replicas) for _ in range(points_per_replica)]

    # --- Plotting Setup ---
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.set_title(f"Interactive PCA Projection: {protein_name}\n(Click on a point)", fontsize=16)

    # The 'picker' argument enables mouse click detection on data points.
    ax.scatter(data[:, 0], data[:, 1], c=point_colors, alpha=0.7, s=12, picker=5)

    # --- Event Handler Function ---
    def on_pick(event):
        """Callback function triggered when a data point is clicked."""
        point_index = event.ind[0]
        replica_number = (point_index // points_per_replica) + 1
        frame_number = (point_index % points_per_replica) + 1
        x_coord, y_coord = data[point_index]

        # Print details to the console.
        print("-" * 25)
        print(f"Point Clicked:")
        print(f"  Coordinates (PC1, PC2): ({x_coord:.3f}, {y_coord:.3f})")
        print(f"  Data Array Index: {point_index}")
        print(f"  Replica Number: {replica_number}")
        print(f"  Timeframe: {frame_number}")
        print("-" * 25)

    # Connect the event handler to the figure.
    fig.canvas.mpl_connect('pick_event', on_pick)

    # --- Formatting ---
    xmin, xmax, ymin, ymax = limits
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_xlabel("PC1 (nm)", fontsize=18)
    ax.set_ylabel("PC2 (nm)", fontsize=18)
    ax.tick_params(axis='both', which='major', labelsize=16)
    ax.grid(True)

    # --- Legend ---
    amber_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='olive', markersize=10, label="AMBER")
    charmm_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='cyan', markersize=10, label="CHARMM")
    sirah_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='brown', markersize=10, label="SIRAH")
    ax.legend(handles=[amber_patch, charmm_patch, sirah_patch], loc='upper right', fontsize=12)

    plt.show()


if __name__ == "__main__":
    # --- Configuration ---
    base_path = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA'
    protein_name = "FkpA"

    # 1. DEFINE FILES NEEDED TO CALCULATE AXIS LIMITS
    # This ensures the interactive plot is scaled to show all conformational space.
    file_information = {
        "AMBER": os.path.join(base_path, f'AMBER/{protein_name}_proj.xvg'),
        "CHARMM": os.path.join(base_path, f'CHARMM/{protein_name}_proj.xvg'),
        "SIRAH": os.path.join(base_path, f'SIRAH/{protein_name}_proj.xvg'),
        "M3": os.path.join(base_path, f'M3/{protein_name}_proj.xvg'),
        "M2": os.path.join(base_path, f'M2/{protein_name}_proj.xvg'),
        "M2PW": os.path.join(base_path, f'M2PW/{protein_name}_proj.xvg')
    }

    # 2. CALCULATE GLOBAL AXIS LIMITS
    print(f"Calculating global axis limits for {protein_name}...")
    global_limits = get_data_and_global_limits(file_information)
    print(
        f"Global limits determined: X={global_limits[0]:.2f}-{global_limits[1]:.2f}, Y={global_limits[2]:.2f}-{global_limits[3]:.2f}")

    # 3. LAUNCH THE INTERACTIVE PLOT
    # Define the path to the combined data file for plotting.
    combined_plot_path_ACS = os.path.join(base_path, f'AMBER_CHARMM_comp/AMBERCHARMMSIRAH_{protein_name}_proj.xvg')

    print(f"\nLaunching interactive plot for {protein_name}...")
    print("Click on any point in the plot to see its details in the console.")

    # Call the interactive plotting function.
    plot_interactive_projection(combined_plot_path_ACS, limits=global_limits, protein_name=protein_name)

    print("\nInteractive session finished. ✅")