import os
import numpy as np
import matplotlib.pyplot as plt

# Load SASA data from the xvg file
def load_sasa_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            try:
                values = list(map(float, line.split()))
            except ValueError:
                print(f"Skipping malformed line in {filename}: {line.strip()}")
                continue
            data.append(values)
    return np.array(data)

# Plot SASA data for a group of sub-subfolders
def plot_sasa_group(ax, folder_data):
    for subfolder, data in folder_data.items():
        time_us = data[:, 0] / 1e6  # Convert time from ps to µs
        sasa_total = data[:, 1]
        ax.plot(time_us, sasa_total)

    ax.set_xlabel('Time (µs)', fontsize=14)
    ax.set_ylabel('SASA (nm²)', fontsize=14)

    # Add dashed horizontal lines at X-ray structure values
    ax.axhline(122.918, color='purple', linestyle='--')
    ax.axhline(122.107, color='green', linestyle='--')
    ax.axhline(118.249, color='yellow', linestyle='--')
    ax.axhline(113.172, color='red', linestyle='--')

    ax.set_xticks(np.arange(0, max(time_us) + 0.1, 0.2))  # Set x ticks every 0.2 µs
    ax.set_yticks(np.arange(110, 136, 5))  # Set y ticks every 5
    ax.set_ylim(110, 135)  # Set y-axis range
    ax.tick_params(axis='both', which='major', labelsize=12)
    ax.grid(True)
    ax.set_box_aspect(1/1.5)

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
                plot_sasa_group(ax, group_data[key])

    plt.subplots_adjust(hspace=0.5, wspace=0.2)  # Increase spacing between subplots
    plt.savefig("SASA_grid_plot.png")
    plt.close()
    print("Grid plot saved as SASA_grid_plot.png")

def main():
    base_dir = '.'  # Base directory to start looking for subfolders
    group_data = {}

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    # Traverse the directory structure
    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file.endswith("RbsB_sasa.xvg"):
                parent_folder = os.path.basename(os.path.dirname(root))
                subfolder_name = os.path.basename(root)
                parts = parent_folder.split('_')
                if len(parts) < 2:
                    continue
                protein, force_field = '_'.join(parts[:-1]), parts[-1]
                if protein not in row_order or force_field not in col_order:
                    continue
                filepath = os.path.join(root, file)
                if (force_field, protein) not in group_data:
                    group_data[(force_field, protein)] = {}
                data = load_sasa_data(filepath)
                group_data[(force_field, protein)][subfolder_name] = data

    plot_all_groups_in_grid(group_data)

if __name__ == "__main__":
    main()
