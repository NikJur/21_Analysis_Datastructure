import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde

"""
This script analyzes and compares Radius of Gyration (RoG) data for the RbsB
protein, focusing specifically on the AlphaFold (AF) structure simulations.
It compares the results across three all-atom force fields: AMBER, CHARMM, and SIRAH.

Key operations include:
1.  Scanning the specified base directory for subfolders corresponding to the
    AF structure simulated with the target force fields (e.g., 'AF_AMBER').
2.  Locating and parsing all 'RbsB_gyrate.xvg' files within these folders.
3.  Aggregating all RoG data points for each force field into a single dataset.
4.  Generating a single, publication-quality overlaid density plot using Kernel
    Density Estimation (KDE) to visualize and compare the RoG distributions.
5.  Including reference RoG values from key X-ray structures as vertical dashed lines.
"""

# --- Configuration ---

# Base directory for the '26_RbsB_only' analysis project.
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only"

# Target force fields to search for and include in the analysis.
TARGET_FORCE_FIELDS = ["AMBER", "CHARMM", "SIRAH"]


# --- Core Functions ---

def load_rog_data_from_xvg(filename):
    """
    Loads total Radius of Gyration data from a GROMACS .xvg file.

    This function is optimized to read the second column (index 1), which
    contains the total RoG, skipping all header and comment lines.

    Args:
        filename (str): The path to the .xvg file.

    Returns:
        numpy.ndarray: A 1D array of RoG values (in nm), or None if an error occurs.
    """
    try:
        # Use np.loadtxt for efficient parsing of the required column.
        data = np.loadtxt(
            filename,
            comments=['@', '#'],
            usecols=(1,)
        )
        return data
    except (ValueError, IndexError) as e:
        print(f"Error loading data from {filename}: {e}")
        return None
    except FileNotFoundError:
        # This case is handled in the main loop, so no message is needed here.
        return None


def plot_combined_rog_densities(data_collection):
    """
    Generates and saves an overlaid KDE plot to compare RoG distributions.

    This method plots all density curves on the same axes with no vertical
    offset, allowing for direct comparison of peak positions and distribution shapes.

    Args:
        data_collection (dict): A dictionary where keys are force field names
                                and values are arrays of aggregated RoG data.
    """
    # Order the force fields for consistent plot layering.
    plot_order = ['AMBER', 'CHARMM', 'SIRAH']

    fig, ax = plt.subplots(figsize=(7, 5), dpi=600)

    # Color palette for the three force fields.
    colors = {
        'AMBER': 'olive',
        'CHARMM': 'cyan',
        'SIRAH': 'brown'
    }

    # Define a common x-axis range for all KDE plots to ensure comparability.
    x_grid = np.linspace(1.85, 2.20, 500)

    for ff_name in plot_order:
        data = data_collection.get(ff_name)
        if data is not None and len(data) > 0:
            # Perform Kernel Density Estimation.
            kde = gaussian_kde(data)
            density = kde(x_grid)

            # Plot the filled area for visual appeal.
            ax.fill_between(x_grid, 0, density,
                            alpha=0.4, color=colors.get(ff_name, 'gray'))

            # Plot a solid line for a clean edge and for the legend.
            ax.plot(x_grid, density, color=colors.get(ff_name, 'gray'),
                    lw=1.5, label=ff_name)

    # Add vertical dashed lines for reference X-ray structures.
    ax.axvline(2.0891, color='purple', linestyle='--', label='1ba2_A X-ray')
    ax.axvline(2.0480, color='green', linestyle='--', label='1ba2_B X-ray')
    ax.axvline(2.0214, color='gold', linestyle='--', label='1urp X-ray')
    ax.axvline(1.9217, color='red', linestyle='--', label='2DRI X-ray')

    # --- Plot Formatting ---
    ax.set_xlabel('Radius of Gyration (nm)', fontsize=20)
    ax.set_ylabel('Density', fontsize=20)
    ax.tick_params(axis='both', which='major', labelsize=18)

    ax.set_xlim(1.85, 2.20)
    ax.set_ylim(bottom=0,top=45) # Ensure the y-axis starts at 0.
    ax.set_xticks(np.arange(1.85, 2.21, 0.1))
    ax.set_yticks((0,10,20,30,40))
    ax.grid(True, linestyle='-', alpha=0.8)

    # Add a legend to identify the force fields.
    # ax.legend(fontsize=12)

    # --- Save Figure ---
    output_filename = "RoG_AF-Structure_FF_comparison.png"
    plt.savefig(output_filename, bbox_inches='tight')
    plt.show()
    plt.close()
    print(f"\n✅ Plot for AF structure saved as {output_filename}")


def main():
    """
    Main function to drive data aggregation and plotting for the AlphaFold structure.
    """
    # Initialize a dictionary to hold lists of data for each force field.
    aggregated_data = {ff: [] for ff in TARGET_FORCE_FIELDS}
    print("Starting analysis of RbsB RoG for the AF structure...")

    # Recursively walk through the base directory.
    for root, dirs, files in os.walk(BASE_DIR):
        if "RbsB_gyrate.xvg" in files:
            filepath = os.path.join(root, "RbsB_gyrate.xvg")
            folder_name = os.path.basename(root)
            parent_folder_name = os.path.basename(os.path.dirname(root))

            # MODIFICATION: Check if the parent folder starts with "AF_"
            if parent_folder_name.startswith("AF_"):
                # Identify the force field from the parent folder name.
                for ff in TARGET_FORCE_FIELDS:
                    if parent_folder_name.endswith(f"_{ff}"):
                        print(f"  Found data for {ff} in: {parent_folder_name}/{folder_name}")
                        data = load_rog_data_from_xvg(filepath)
                        if data is not None:
                            aggregated_data[ff].append(data)
                        break # Move to the next file once FF is matched.

    # --- Final Data Processing and Plotting ---
    final_data_collection = {}
    print("\n--- Aggregation Summary ---")
    for ff, data_list in aggregated_data.items():
        if data_list:
            # Concatenate all data arrays into one large array per force field.
            final_data = np.concatenate(data_list)
            final_data_collection[ff] = final_data
            print(f"  {ff}: Aggregated {len(final_data)} total data points from AF structure.")
        else:
            print(f"  {ff}: No data found for AF structure.")

    if final_data_collection:
        plot_combined_rog_densities(final_data_collection)
    else:
        print("\nNo data was aggregated. Cannot generate plot.")


if __name__ == "__main__":
    main()