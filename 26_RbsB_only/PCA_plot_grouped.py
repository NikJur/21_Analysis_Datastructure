import os
import numpy as np
import matplotlib.pyplot as plt


# --- Data Loading Function ---
def load_proj_data(filename):
    """
    Loads PCA projection data from a standard GROMACS .xvg file,
    skipping any header lines.
    """
    data = []
    try:
        with open(filename, 'r') as file:
            for line in file:
                if line.startswith(('#', '@')):
                    continue
                values = list(map(float, line.split()))
                data.append(values)
    except FileNotFoundError:
        print(f"Error: The file {filename} was not found.")
        return np.array([])
    except ValueError:
        print(f"Error: Could not convert data to float in {filename}.")
        return np.array([])
    return np.array(data)


# --- Plotting Helper Function ---
def plot_proj_group(ax, folder_data, color=None):
    """
    Plots multiple datasets from a dictionary onto a given Matplotlib Axes object.
    Each item in folder_data is a separate dataset to be plotted.
    """
    for subfolder, data in folder_data.items():
        if data.size == 0:
            continue  # Skip empty data arrays

        # Assumes PC1 and PC2 are the second and third columns if available,
        # otherwise uses the first two columns.
        if data.shape[1] >= 3:
            x = data[:, 1]
            y = data[:, 2]
        else:
            x = data[:, 0]
            y = data[:, 1]

        # Use a solid color if provided
        if color:
            ax.scatter(x, y, s=5, alpha=0.7, color=color)
        else:
            # Otherwise, label each dataset for a potential legend
            ax.scatter(x, y, s=5, alpha=0.7, label=subfolder)

    # --- Formatting for the subplot ---
    ax.set_xlabel('PC1 (nm)', fontsize=12)
    ax.set_ylabel('PC2 (nm)', fontsize=12)
    ax.set_xlim(-10, 20)
    ax.set_ylim(-20, 10)
    ax.grid(True)
    ax.set_box_aspect(1)  # Enforces a square aspect ratio


# --- Plotting Function 1: Grid Separated by Force Field ---
def plot_all_proj_groups(group_data):
    """
    Creates a 6x3 grid of plots, with each subplot showing a single
    protein/force-field combination.
    """
    fig, axes = plt.subplots(6, 3, figsize=(18, 18), dpi=600)
    axes = axes.ravel()

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    # Loop over grid positions according to the predefined order
    for i, protein in enumerate(row_order):
        for j, field in enumerate(col_order):
            ax = axes[i * 3 + j]
            key = (field, protein)

            if key in group_data:
                plot_proj_group(ax, group_data[key])  # No color to let matplotlib decide
            else:
                # Add text to indicate no data was found
                ax.text(0.5, 0.5, 'No data', ha='center', va='center', transform=ax.transAxes)

    plt.subplots_adjust(hspace=0.5, wspace=0.3)
    plt.savefig("PCA_proj_grid_plot.png")
    plt.close()
    print("\nGrid plot saved as PCA_proj_grid_plot.png")


# --- Plotting Function 2: Grid with Combined Force Fields ---
def plot_combined_proj_per_protein(group_data):
    """
    Creates a 2x3 grid of plots, one for each protein, combining data from
    all available force fields.
    """
    fig, axes = plt.subplots(2, 3, figsize=(12, 8), dpi=600)
    axes = axes.ravel()  # Flattens the 2x3 grid into a 1D array for easy iteration

    protein_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]

    for i, protein in enumerate(protein_order):
        ax = axes[i]
        combined_data = {}

        # This block combines data from all force fields for a single protein
        for field in ["AMBER", "CHARMM", "SIRAH"]:
            key = (field, protein)
            if key in group_data:  # Safety check: only proceed if data exists
                for subfolder, data_array in group_data[key].items():
                    new_key = f"{field}_{subfolder}"
                    combined_data[new_key] = data_array

        if combined_data:
            plot_proj_group(ax, combined_data, color='blue')


    plt.tight_layout()
    plt.savefig("PCA_proj_combined_FFs.png")
    plt.close()
    print("\nCombined force field plot saved as PCA_proj_combined_FFs.png")


# --- Main Function 1: Gathers data for plot_all_proj_groups ---
def main():
    """
    Sets the directory, finds all relevant data files, and calls the function
    to plot data separated by force field.
    """
    base_dir = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only'
    group_data = {}

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    print(f"Searching for data in: {os.path.abspath(base_dir)}")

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

    if not group_data:
        print("\nWarning: No data was found.")

    plot_all_proj_groups(group_data)


# --- Main Function 2: Gathers data for plot_combined_proj_per_protein ---
def main_FFs_combined():
    """
    Sets the directory, finds all relevant data files, and calls the function
    to plot data with force fields combined.
    """
    base_dir = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only'
    group_data = {}

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    print(f"Searching for data in: {os.path.abspath(base_dir)}")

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

    if not group_data:
        print("\nWarning: No data was found.")

    plot_combined_proj_per_protein(group_data)


# --- Script Entry Point ---
if __name__ == "__main__":
    # To run the 6x3 grid plot (separated by force field), uncomment the next line:
    main()

    # To run the 2x3 grid plot (with force fields combined), use this line:
    main_FFs_combined()
