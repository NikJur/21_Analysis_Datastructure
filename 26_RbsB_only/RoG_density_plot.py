import os
import numpy as np
import matplotlib.pyplot as plt

"""
This script automates the analysis and visualization of Radius of Gyration (RoG) data
from molecular dynamics simulations, primarily focusing on the RbsB protein.

It performs the following key operations:
1.  Loads RoG data from GROMACS-generated '.xvg' files, skipping header information.
2.  Generates density plots (histograms) of RoG values, with consistent plotting
    parameters and inclusion of reference X-ray structure RoG values as dashed lines.
3.  Creates a comprehensive grid of RoG density plots for various protein-force field
    combinations, saved as 'RoG_grid_plot.png'. This plot uses a single color for all densities.
4.  Generates a second set of plots where densities for different force fields
    are overlaid on a single subplot for each protein, allowing for easy comparison
    of force field effects, saved as 'RoG_combined_rows_plot.png'.
5.  Specifically analyses the '2DRI_withRibose' protein simulated with the 'AMBER'
    force field from a designated 'Take_7' simulation run. It splits this data
    into the last 200 ns and the preceding simulation time, plotting their
    respective RoG densities to assess simulation stability and convergence.
    This plot is saved as '2DRI_withRibose_AMBER_density_plot_Take_7.png'.

The script assumes a specific directory structure where '.xvg' files
(named 'RbsB_gyrate.xvg') are located within folders named
'PROTEIN_NAME_FORCE_FIELD' (e.g., '1ba2_A_AMBER').
"""

# Load the RoG data from the xvg file
def load_rog_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)


# Plot the RoG density for a specific protein-force field combination
def plot_rog_density(ax, protein_name, force_field, data, color):
    if data is None or len(data) == 0:
        return

    rog_values = data[:, 1]
    bin_range = (np.min(rog_values), np.max(rog_values))
    ax.hist(rog_values, bins=30, density=True, alpha=0.7, label=protein_name, color=color, range=bin_range)

    # Add dashed horizontal lines at X-ray structure values
    ax.axvline(2.0891, color='purple', linestyle='--')
    ax.axvline(2.0480, color='green', linestyle='--')
    ax.axvline(2.0214, color='yellow', linestyle='--')
    ax.axvline(1.9217, color='red', linestyle='--')

    ax.set_xlabel('Radius of Gyration (nm)', fontsize=14)
    ax.set_ylabel('Density', fontsize=14)
    ax.set_xlim(1.85, 2.20)
    ax.set_ylim(0, 55.0)
    # Set y-ticks every 10 units
    ax.set_yticks(np.arange(0, 55, 10))
    ax.set_xticks(np.arange(1.85, 2.25, 0.10))

    ax.tick_params(axis='both', which='major', labelsize=12)
    ax.grid(True)
    ax.set_box_aspect(1 / 1.5)  # Maintain aspect ratio


# Create a grid plot for all protein-force field combinations
def plot_all_rog_densities(grid_data):
    fig, axes = plt.subplots(6, 3, figsize=(18, 18), dpi=600)
    axes = axes.ravel()

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    for i, protein in enumerate(row_order):
        for j, field in enumerate(col_order):
            ax = axes[i * 3 + j]
            key = (field, protein)
            if key in grid_data:
                # Use blue for all densities in RoG_grid_plot.png
                color = 'blue'
                plot_rog_density(ax, protein, field, grid_data[key], color)
            else:
                ax.axis('off')

    plt.subplots_adjust(hspace=0.5, wspace=0.2)
    plt.savefig("RoG_grid_plot.png")
    plt.close()
    print("Grid plot saved as RoG_grid_plot.png")

    # Create the second plot with each row in the same plot (2x3 grid)
    fig, axes = plt.subplots(2, 3, figsize=(18, 10), dpi=600)
    axes = axes.ravel()  # Flatten for easy indexing

    for i, protein in enumerate(row_order):
        ax = axes[i]
        colors = {'AMBER': 'olive', 'CHARMM': 'cyan', 'SIRAH': 'brown'}
        for field in col_order:
            key = (field, protein)
            if key in grid_data:
                color = colors[field]
                plot_rog_density(ax, protein, field, grid_data[key], color)

        ax.set_xlabel('Radius of Gyration (nm)', fontsize=18)
        ax.set_ylabel('Density', fontsize=18)
        ax.set_xlim(1.85, 2.20)
        ax.set_ylim(0, 55.0)
        ax.grid(True)
        ax.tick_params(labelsize=14)

    plt.subplots_adjust(hspace=0.5)
    plt.savefig("RoG_combined_rows_plot.png")
    plt.close()
    print("Combined rows plot saved as RoG_combined_rows_plot.png")


# Plot the density for "2DRI_withRibose" for AMBER, separating the last 200 ns and the rest for Take_2
def plot_2dri_with_ribose_amber_density(grid_data, base_dir):
    # Only look at 2DRI_withRibose for AMBER force field in the Take_2 folder
    protein_name = "2DRI_withRibose"
    force_field = "AMBER"
    take_2_folder = os.path.join(base_dir, "2DRI_withRibose_AMBER", "Take_7")

    print(f"Looking for data in: {take_2_folder}")

    # Check if Take_2 folder exists
    if not os.path.exists(take_2_folder):
        print(f"Folder {take_2_folder} does not exist.")
        return

    # Initialize empty list to hold the data from Take_2 folder
    data = []

    for root, dirs, files in os.walk(take_2_folder):
        for file in files:
            # Check if file matches the expected pattern
            if file.endswith("RbsB_gyrate.xvg"):
                filepath = os.path.join(root, file)
                print(f"Found file: {filepath}")

                if (force_field, protein_name) not in grid_data:
                    grid_data[(force_field, protein_name)] = None

                new_data = load_rog_data(filepath)
                if new_data is not None:
                    data.append(new_data)

    if not data:
        print(f"Data for {protein_name} with {force_field} not found in Take_7!")
        return

    # Combine all the data from the Take_2 folder
    data = np.concatenate(data)

    # Split the data into the last 200 ns and the rest
    last_200ns_data = data[-200:]
    rest_data = data[:-200]

    fig, axes = plt.subplots(1, 2, figsize=(12, 6), dpi=600)

    # Plot for the last 200 ns
    plot_rog_density(axes[0], protein_name, force_field, last_200ns_data, color='blue')
    axes[0].set_title('Last 200 ns')

    # Plot for the rest
    plot_rog_density(axes[1], protein_name, force_field, rest_data, color='blue')
    axes[1].set_title('Rest of the data')

    plt.tight_layout()
    plt.savefig("2DRI_withRibose_AMBER_density_plot_Take_7.png")
    plt.close()
    print("2DRI_withRibose AMBER density plot for Take_7 saved as 2DRI_withRibose_AMBER_density_plot_Take_7.png")


# Main function to scan directories and collect data
def main():
    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only"
    grid_data = {}

    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file == "RbsB_gyrate.xvg":
                folder_name = os.path.basename(os.path.dirname(root))
                parts = folder_name.rsplit('_', 1)
                if len(parts) != 2:
                    continue
                protein_name, force_field = parts
                filepath = os.path.join(root, file)

                if (force_field, protein_name) not in grid_data:
                    grid_data[(force_field, protein_name)] = None

                data = load_rog_data(filepath)
                if data is not None:
                    grid_data[(force_field, protein_name)] = data

    plot_all_rog_densities(grid_data)
    plot_2dri_with_ribose_amber_density(grid_data, base_dir)


if __name__ == "__main__":
    main()
