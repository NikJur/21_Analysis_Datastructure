import os
import numpy as np
import matplotlib.pyplot as plt


# Function to load PCA projection data from an xvg file
def load_proj_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            # Skip header lines starting with '#' or '@'
            if line.startswith(('#', '@')):
                continue
            # Convert remaining lines to floats (assumes two columns: PC1 and PC2)
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)


# Function to plot PCA projection data for a group of subfolders on one Axes
def plot_proj_group(ax, folder_data, color=None):
    for subfolder, data in folder_data.items():
        # If there are three or more columns, assume the first column might be a time/index,
        # and the next two are the PCA projections. Otherwise, use the first two columns.
        if data.shape[1] >= 3:
            x = data[:, 1]
            y = data[:, 2]
        else:
            x = data[:, 0]
            y = data[:, 1]
        if color:
            ax.scatter(x, y, s=5, alpha=0.7, color=color)
        else:
            ax.scatter(x, y, s=5, alpha=0.7, label=subfolder)

    ax.set_xlabel('PC1 (nm)', fontsize=12)
    ax.set_ylabel('PC2 (nm)', fontsize=12)
    ax.set_xlim(-10, 20)
    ax.set_ylim(-20, 10)
    ax.grid(True)
    # Uncomment the next line to display the legend (if not too crowded)
    # ax.legend(fontsize=8)
    ax.set_box_aspect(1)  # Equal aspect ratio


# Function to create a grid of subplots for all PCA projection groups
def plot_all_proj_groups(group_data):
    fig, axes = plt.subplots(6, 3, figsize=(18, 18), dpi=600)
    axes = axes.ravel()

    # Define the order of rows (proteins) and columns (force fields)
    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    # Loop over grid positions according to the predefined order
    for i, protein in enumerate(row_order):
        for j, field in enumerate(col_order):
            ax = axes[i * 3 + j]
            key = (field, protein)
            if key in group_data:
                plot_proj_group(ax, group_data[key])
            else:
                ax.set_title(f"{field}, {protein}\nNo data", fontsize=10)

    plt.subplots_adjust(hspace=0.5, wspace=0.3)
    plt.savefig("PCA_proj_grid_plot.png")
    plt.close()
    print("Grid plot saved as PCA_proj_grid_plot.png")

def plot_combined_proj_per_protein(group_data):
    fig, axes = plt.subplots(2, 3, figsize=(12, 8), dpi=600)
    axes = axes.ravel()

    # Desired layout order: top row then bottom row
    protein_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]

    for i, protein in enumerate(protein_order):
        ax = axes[i]
        combined_data = {}
        for field in ["AMBER", "CHARMM", "SIRAH"]:
            key = (field, protein)
            if key in group_data:
                combined_data.update(group_data[key])
        if combined_data:
            plot_proj_group(ax, combined_data, color='blue')
            # ax.set_title(protein, fontsize=10)
        else:
            ax.set_title(f"{protein}\nNo data", fontsize=10)

    plt.tight_layout()
    plt.savefig("PCA_proj_combined_FFs.png")
    plt.close()
    print("Combined force field plot saved as PCA_proj_combined_FFs.png")


# Main script: search for "RbsB_proj.xvg" files in the directory tree,
# group them by protein and force field (extracted from the parent folder name),
# and then plot them.
def main():
    base_dir = '.'  # Starting directory (adjust as needed)
    group_data = {}

    # Define the expected protein (row) and force field (column) order
    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    # Traverse the directory structure looking for "RbsB_proj.xvg" files
    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file == "RbsB_proj.xvg":
                # Use the parent folder name to determine protein and force field.
                # For example, a parent folder "2DRI_withRibose_SIRAH" is split into:
                # protein = "2DRI_withRibose", force_field = "SIRAH"
                parent_folder = os.path.basename(os.path.dirname(root))
                subfolder_name = os.path.basename(root)
                parts = parent_folder.split('_')
                if len(parts) < 2:
                    continue
                protein = '_'.join(parts[:-1])
                force_field = parts[-1]
                if protein not in row_order or force_field not in col_order:
                    continue
                filepath = os.path.join(root, file)
                if (force_field, protein) not in group_data:
                    group_data[(force_field, protein)] = {}
                data = load_proj_data(filepath)
                group_data[(force_field, protein)][subfolder_name] = data

    plot_all_proj_groups(group_data)

def main_FFs_combined():
    base_dir = '.'
    group_data = {}

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file == "RbsB_proj.xvg":
                parent_folder = os.path.basename(os.path.dirname(root))
                subfolder_name = os.path.basename(root)
                parts = parent_folder.split('_')
                if len(parts) < 2:
                    continue
                protein = '_'.join(parts[:-1])
                force_field = parts[-1]
                if protein not in row_order or force_field not in col_order:
                    continue
                filepath = os.path.join(root, file)
                if (force_field, protein) not in group_data:
                    group_data[(force_field, protein)] = {}
                data = load_proj_data(filepath)
                group_data[(force_field, protein)][subfolder_name] = data

    plot_combined_proj_per_protein(group_data)

if __name__ == "__main__":
    # main()
    main_FFs_combined()