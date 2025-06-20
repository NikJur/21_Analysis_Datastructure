import os
import numpy as np
import matplotlib.pyplot as plt

"""
This script is designed to visualize the time evolution of the Radius of Gyration (RoG)
for various protein-force field combinations from molecular dynamics simulations.
It focuses on plotting individual simulation replicates ('Take_X' runs) as
separate trajectories on a single subplot, allowing for direct visual comparison
of convergence and consistency across runs.

Key operations performed:
1.  **Data Loading (`load_gyrate_data`)**: Reads RoG data from GROMACS '.xvg' files,
    typically named 'RbsB_gyrate.xvg', by skipping header lines and parsing
    time (first column) and RoG (second column) values.
2.  **Trajectory Plotting (`plot_gyrate_group`)**:
    * For a given protein and force field combination, it plots the RoG
        value (in nm) against simulation time (converted to microseconds, µs).
    * Crucially, it plots *multiple individual simulation replicates* (e.g.,
        'Take_1', 'Take_2', etc.) on the *same subplot*, allowing their
        trajectories to be overlaid and compared directly.
    * Adds dashed horizontal lines at specific RoG values (2.0891, 2.0480, 2.0214, 1.9217 nm)
        which likely represent X-ray crystallography structure values, serving as reference points.
    * Applies consistent axis labels, tick formatting (x-ticks every 0.2 µs, y-ticks every 0.1 nm),
        and sets a fixed y-axis range (1.8 to 2.2 nm) for better comparability across plots.
3.  **Grid Plot Generation (`plot_all_groups_in_grid`)**:
    * Creates a comprehensive `6x3` grid of subplots.
    * The rows are organized by protein names ("1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF").
    * The columns are organized by force field names ("AMBER", "CHARMM", "SIRAH").
    * Each cell in this grid will contain the overlaid RoG trajectories for all
        found 'Take_X' runs corresponding to that specific protein and force field.
4.  **Directory Traversal (`main`)**:
    * Scans a specified base directory (defaults to the current directory `'.'`).
    * Identifies 'RbsB_gyrate.xvg' files within a specific folder structure,
        assuming the format 'PROTEIN_NAME_FORCE_FIELD/Take_X/RbsB_gyrate.xvg'.
    * Parses the protein name and force field from the directory structure.
    * Collects all RoG data for each 'Take_X' run under its respective
        (force_field, protein) key in a dictionary.
5.  **Output**: Saves the generated grid plot as 'RoG_grid_plot.png'.

This script is particularly useful for visually inspecting the time-dependent
behavior and convergence of molecular dynamics simulations, as well as
comparing the consistency of results across different simulation replicates
for various protein-force field systems.
"""

# Load the data from the xvg file
def load_gyrate_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)

# Plot the RoG values for a group of sub-subfolders
def plot_gyrate_group(ax, group_name, folder_data):
    for subfolder, data in folder_data.items():
        time_us = data[:, 0] / 1e6  # Convert time from ps to µs
        rg_total = data[:, 1]
        ax.plot(time_us, rg_total)

    # Add dashed horizontal lines at X-ray structure values
    ax.axhline(2.0891, color='purple', linestyle='--')
    ax.axhline(2.0480, color='green', linestyle='--')
    ax.axhline(2.0214, color='yellow', linestyle='--')
    ax.axhline(1.9217, color='red', linestyle='--')

    ax.set_xlabel('Time (µs)', fontsize=14)
    ax.set_ylabel('RoG (nm)', fontsize=14)
    ax.set_xticks(np.arange(0, max(time_us) + 0.1, 0.2))  # Set x ticks every 0.2 µs
    ax.set_yticks(np.arange(1.8, 2.3, 0.1))  # Set y ticks every 0.1
    ax.set_ylim(1.8, 2.2)  # Set y-axis range to 1.8 to 2.2
    ax.tick_params(axis='both', which='major', labelsize=12)
    ax.grid(True)
    ax.set_box_aspect(1/1.5)  # Make the subplot more square


# Create a big grid for all the plots
def plot_all_groups_in_grid(group_data):
    fig, axes = plt.subplots(6, 3, figsize=(18, 18), dpi=600)
    axes = axes.ravel()

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    for i, protein in enumerate(row_order):
        for j, field in enumerate(col_order):
            ax = axes[i * 3 + j]

            key = (field, protein)
            if key in group_data:
                plot_gyrate_group(ax, protein, group_data[key])  # Ensure correct matching

    plt.subplots_adjust(hspace=0.5, wspace=0.2)  # Increase spacing between subplots
    plt.savefig("RoG_grid_plot.png")
    plt.close()
    print("Grid plot saved as RoG_grid_plot.png")


def main():
    base_dir = '.'  # Base directory to start looking for subfolders
    group_data = {}

    # Define the expected row and column structure
    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    # Traverse the directory structure
    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file == "RbsB_gyrate.xvg":
                parent_folder = os.path.basename(os.path.dirname(root))  # Ex: "AMBER"
                subfolder_name = os.path.basename(root)  # Ex: "Take_1"

                # Extract protein and force field names from the parent folder
                parts = parent_folder.split('_')
                if len(parts) < 2:
                    continue  # Skip folders that don't match expected naming

                protein, force_field = '_'.join(parts[:-1]), parts[-1]  # Split correctly

                # Ensure the keys match the order from the angle script
                if protein not in row_order or force_field not in col_order:
                    continue  # Ignore unexpected folders

                filepath = os.path.join(root, file)

                if (force_field, protein) not in group_data:
                    group_data[(force_field, protein)] = {}

                data = load_gyrate_data(filepath)
                group_data[(force_field, protein)][subfolder_name] = data

    # Plot all groups in a grid
    plot_all_groups_in_grid(group_data)


if __name__ == "__main__":
    main()
