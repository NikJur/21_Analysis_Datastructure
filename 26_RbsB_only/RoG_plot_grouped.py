import os
import numpy as np
import matplotlib.pyplot as plt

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
