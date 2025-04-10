import os
import numpy as np
import matplotlib.pyplot as plt

# Load the data from the xvg file
def load_rmsf_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)

# Plot the RMSF values for a group of sub-subfolders
def plot_rmsf_group(ax, folder_data):
    for subfolder, data in folder_data.items():
        residue_numbers = data[:, 0] - 25  # Shift x-axis by -25
        rmsf_values = data[:, 1]  # RMSF values
        ax.plot(residue_numbers, rmsf_values)

    # Add yellow highlighter bands for specific residue ranges
    highlight_ranges = [(98, 108), (229, 239), (260, 270)]
    for start, end in highlight_ranges:
        ax.axvspan(start, end, color='yellow', alpha=0.3)

    ax.set_xticks(np.arange(0, max(residue_numbers) + 1, 50))  # Set x ticks every 200 ns
    ax.set_xlabel('Residue Number', fontsize=12)
    ax.set_ylabel('RMSF (nm)', fontsize=14)
    ax.set_ylim(0.0, 0.6)  # Adjust y-axis range for typical RMSF values
    ax.tick_params(axis='both', which='major', labelsize=12)
    ax.grid(True)
    ax.set_box_aspect(1/1.5)  # Maintain aspect ratio

# Create a grid of subplots for all RMSF data
def plot_all_rmsf_groups(group_data):
    fig, axes = plt.subplots(6, 3, figsize=(18, 18), dpi=600)
    axes = axes.ravel()

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    for i, protein in enumerate(row_order):
        for j, field in enumerate(col_order):
            ax = axes[i * 3 + j]
            key = (field, protein)
            if key in group_data:
                plot_rmsf_group(ax, group_data[key])

    plt.subplots_adjust(hspace=0.5, wspace=0.2)
    # plt.savefig("RMSF_grid_plot.png")       ######################################################
    plt.savefig("RMSF_grid_plot_last800ns.png")
    plt.close()
    # print("Grid plot saved as RMSF_grid_plot.png")       ######################################################
    print("Grid plot saved as RMSF_grid_plot_last800ns.png")


# Main script
def main():
    base_dir = '.'  # Base directory to start looking for subfolders
    group_data = {}

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    # Traverse the directory structure
    for root, dirs, files in os.walk(base_dir):
        for file in files:
            # if file == "RbsB_rmsf.xvg":       ######################################################
            if file == "RbsB_rmsf_last800.xvg":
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
                data = load_rmsf_data(filepath)
                group_data[(force_field, protein)][subfolder_name] = data

    plot_all_rmsf_groups(group_data)

if __name__ == "__main__":
    main()
