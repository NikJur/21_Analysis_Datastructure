import os
import numpy as np
import matplotlib.pyplot as plt


# Function to load PCA projection data from an xvg file (unchanged)
def load_proj_data(filename):
    """Loads PCA projection data from a standard GROMACS .xvg file."""
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('#', '@')):
                continue
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)


# Helper function to plot a group of datasets (unchanged)
def plot_proj_group(ax, folder_data, color):
    """Plots multiple datasets from a dictionary onto a given Axes."""
    for subfolder, data in folder_data.items():
        if data.shape[1] >= 3:
            x, y = data[:, 1], data[:, 2]
        else:
            x, y = data[:, 0], data[:, 1]
        ax.scatter(x, y, s=5, alpha=0.7, color=color)


# Function to load the reference (red) data (unchanged)
def load_reference_data(base_paths):
    """Loads reference PCA data from a list of specified base directories."""
    reference_data = []
    for path in base_paths:
        for i in range(1, 6):
            take_folder = os.path.join(path, f"Take_{i}")
            filepath = os.path.join(take_folder, "RbsB_proj.xvg")
            if os.path.exists(filepath):
                print(f"Loading reference file: {filepath}")
                data = load_proj_data(filepath)
                reference_data.append(data)
            else:
                print(f"Warning: Reference file not found at {filepath}")
    return reference_data


# --- RESTORED AND UPDATED: Function to create the grid plot ---
def plot_combined_proj_per_protein(group_data, reference_data):
    """
    Generates a 2x3 grid of plots, one for each protein.
    Each plot contains the reference data (red) with the specific protein's data (blue) on top.
    """
    fig, axes = plt.subplots(2, 3, figsize=(12, 8), dpi=600)
    axes = axes.ravel()

    protein_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]

    for i, protein in enumerate(protein_order):
        ax = axes[i]

        # --- Step 1: Plot Reference Data (Red) first ---
        if reference_data:
            for data in reference_data:
                if data.shape[1] >= 3:
                    x, y = data[:, 1], data[:, 2]
                else:
                    x, y = data[:, 0], data[:, 1]
                ax.scatter(x, y, s=5, alpha=0.3, color='red')

        # --- Step 2: Plot Primary Protein Data (Blue) on top ---
        primary_data_found = False
        for field in ["AMBER", "CHARMM", "SIRAH"]:
            key = (field, protein)
            if key in group_data:
                primary_data_found = True
                plot_proj_group(ax, group_data[key], color='blue')

        # --- Step 3: Formatting ---
        # ax.set_title(protein, fontsize=14)
        ax.set_xlabel('PC1 (nm)', fontsize=16)
        ax.set_ylabel('PC2 (nm)', fontsize=16)
        ax.set_xlim(-10, 20)
        ax.set_ylim(-20, 10)
        ax.set_xticks(np.arange(-10, 21, 5))
        ax.tick_params(axis='both', which='major', labelsize=14)
        ax.grid(True)
        ax.set_box_aspect(1)

        if not primary_data_found:
            print(f"Note: No primary data was plotted for {protein}.")

    plt.tight_layout(pad=1.5)
    plt.savefig("PCA_proj_grid_RbsB_aloneBLUE_vs_RbsB_inCrowdedRED.png")
    plt.close()
    print("\nGrid plot with reference data saved as PCA_proj_grid_with_reference.png")


# Main function to drive the data loading and plotting process
def main():
    """Main function to load all data and generate the grid plot."""
    # Base directory for the primary (blue) data
    base_dir = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only'

    # Base directories for the reference (red) data
    reference_paths = [
        '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH',
        '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER',
        '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer'
    ]

    group_data = {}
    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    print("--- Loading Primary Data (Blue Dots) ---")
    for root, dirs, files in os.walk(base_dir):
        if "RbsB_proj.xvg" in files:
            parent_folder = os.path.basename(os.path.dirname(root))
            subfolder_name = os.path.basename(root)
            parts = parent_folder.split('_')

            if len(parts) < 2: continue

            protein = '_'.join(parts[:-1])
            force_field = parts[-1]

            if protein not in row_order or force_field not in col_order: continue

            filepath = os.path.join(root, "RbsB_proj.xvg")
            key = (force_field, protein)
            if key not in group_data:
                group_data[key] = {}

            data = load_proj_data(filepath)
            group_data[key][subfolder_name] = data

    print("\n--- Loading Reference Data (Red Dots) ---")
    reference_data = load_reference_data(reference_paths)

    # Generate the grid plot
    plot_combined_proj_per_protein(group_data, reference_data)


if __name__ == "__main__":
    main()