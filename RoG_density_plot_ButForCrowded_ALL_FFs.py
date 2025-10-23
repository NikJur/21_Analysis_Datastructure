import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.pyplot import yticks
from scipy.stats import gaussian_kde

"""
This script analyzes Radius of Gyration (RoG) data for the RbsB protein
from molecular dynamics simulations across six different force fields (both
All-Atom and Coarse-Grained).

It performs the following operations:
1.  Scans a specific directory structure to find RoG data files ('RbsB_gyrate.xvg')
    for all configured force fields.
2.  Parses the '.xvg' files to extract the total Radius of Gyration value, which is
    the second column in the data section.
3.  Aggregates the data from all runs for each force field.
4.  Generates a single, publication-quality density plot ('RoG_RbsB_comparison.png')
    that overlays the RoG distributions for the different force fields, allowing for
    direct comparison.
5.  Includes reference RoG values from X-ray structures as vertical dashed lines on the plot.
"""

# --- Configuration ---

# Base directory where the force field folders are located.
# This path should be correct on the machine where the data is stored.
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/"

# Map folder names to the force field names for plotting.
# All force fields are now configured to use .xvg files.
FORCE_FIELD_CONFIG = {
    "20_AMBER":          {"name": "AMBER",  "uses_temp_folder": False},
    "12_AA":             {"name": "CHARMM", "uses_temp_folder": False},
    "13_SIRAH":          {"name": "SIRAH",  "uses_temp_folder": False},
    "9_Martini3":        {"name": "M3",     "uses_temp_folder": True},
    "10_Martini2_nonPW": {"name": "M2",     "uses_temp_folder": True},
    "11_Martini2_PW":    {"name": "M2PW",   "uses_temp_folder": True}
}

# Number of simulation runs to look for in each force field directory.
TAKE_COUNT = 5
TEMP_FOLDER = "3_303K"

# --- Core Functions ---

def load_rog_data_from_xvg(filename):
    """
    Loads total Radius of Gyration data from a GROMACS .xvg file.

    Based on the file format, the total Rg is the second column (index 1).
    This function reads that column, skipping all header and comment lines.

    Args:
        filename (str): The path to the .xvg file.

    Returns:
        numpy.ndarray: A 1D array of RoG values in nm, or None if an error occurs.
    """
    try:
        # Load the data, skipping headers (@, #) and using the second column (index 1).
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
        # This is handled in the main loop, so we don't need to print a message here.
        return None


def plot_combined_rog_densities(data_collection):
    """
    Generates and saves an overlaid density plot to compare RoG distributions.

    This method plots all density curves on the same axes with no
    vertical offset, allowing for direct comparison of peak positions and shapes.

    Args:
        data_collection (dict): A dictionary where keys are force field names
                                and values are arrays of RoG data.
    """
    # Order the force fields for consistent plotting
    plot_order = ['M3', 'M2', 'M2PW', 'SIRAH', 'CHARMM', 'AMBER']

    fig, ax = plt.subplots(figsize=(7, 5), dpi=600)

    # Color palette for all six force fields
    colors = {
        'AMBER': 'olive', 'CHARMM': 'cyan', 'SIRAH': 'brown',
        'M3': 'magenta', 'M2': 'orange', 'M2PW': 'blue'
    }

    # MODIFICATION 1: Set vertical_offset to 0 to overlay all plots.
    # The current_offset variable is now effectively unused but harmless.
    vertical_offset = 0
    current_offset = 0.0

    # Define a common x-axis range for all KDE plots
    x_grid = np.linspace(1.85, 2.20, 500)

    for ff_name in plot_order:
        data = data_collection.get(ff_name)
        if data is not None and len(data) > 0:
            kde = gaussian_kde(data)
            density = kde(x_grid)

            # Plot the filled area (unlabelled, for visual effect)
            ax.fill_between(x_grid, 0, density,
                            alpha=0.4, color=colors.get(ff_name, 'gray'))

            # MODIFICATION 2: Add a label to the line plot for the legend.
            # Plot a solid line on top for a clean edge and for the legend handle.
            ax.plot(x_grid, density, color=colors.get(ff_name, 'gray'),
                    lw=1.5, label=ff_name)

    # Add vertical dashed lines for reference X-ray structures
    # Removed ymax to let the lines span the auto-scaled plot height.
    ax.axvline(2.0891, color='purple', linestyle='--', label='1ba2_A X-ray')
    ax.axvline(2.0480, color='green', linestyle='--', label='1ba2_B X-ray')
    ax.axvline(2.0214, color='gold', linestyle='--', label='1urp X-ray')
    ax.axvline(1.9217, color='red', linestyle='--', label='2DRI X-ray')

    # --- Formatting for the Overlaid Plot ---
    ax.set_xlabel('Radius of Gyration (nm)', fontsize=20)
    ax.set_ylabel('Density', fontsize=20)

    # MODIFICATION 3: Removed set_yticks([]) to restore automatic Y-axis ticks.
    # The y-axis now represents a true quantitative density scale.
    ax.tick_params(axis='both', which='major', labelsize=18)

    ax.set_xlim(1.85, 2.20)
    # Let matplotlib determine the best Y-limit automatically
    ax.set_ylim(bottom=0)
    ax.set_xticks(np.arange(1.85, 2.21, 0.1))
    ax.grid(True, linestyle='-', alpha=0.8)

    # MODIFICATION 4: Added a legend to identify the different curves.
    # ax.legend(fontsize=12)

    # Save the figure
    output_filename = "RoG_RbsB_comparison_Overlaid.png"
    plt.savefig(output_filename, bbox_inches='tight')
    plt.show()
    plt.close()
    print(f"\nOverlaid density plot saved as {output_filename}")

def main():
    """
    Main function to drive the data loading, processing, and plotting from .xvg files.
    """
    aggregated_data = {}
    print("Starting analysis of RbsB Radius of Gyration from .xvg files...")

    for ff_folder, config in FORCE_FIELD_CONFIG.items():
        ff_name = config['name']
        ff_data = []
        print(f"\nProcessing Force Field: {ff_name}")

        # Construct the base path, handling special subdirectories for certain FFs
        current_path = os.path.join(BASE_DIR, ff_folder)
        if ff_folder == "12_AA":
            current_path = os.path.join(current_path, "1_monomer")
        if config.get('uses_temp_folder', False):
            current_path = os.path.join(current_path, TEMP_FOLDER)

        # Loop through each 'Take_*' directory to find the .xvg file
        for i in range(1, TAKE_COUNT + 1):
            take_folder = f"Take_{i}"
            filepath = os.path.join(current_path, take_folder, "RbsB_gyrate.xvg")

            data = load_rog_data_from_xvg(filepath)

            if data is not None:
                print(f"  Loading data from: {filepath}")
                ff_data.extend(data)
            else:
                print(f"  Warning: File not found - {filepath}")

        if ff_data:
            aggregated_data[ff_name] = np.array(ff_data)
            print(f"  -> Successfully aggregated {len(ff_data)} data points for {ff_name}.")
        else:
            print(f"  -> No data found for {ff_name}.")

    if aggregated_data:
        plot_combined_rog_densities(aggregated_data)
    else:
        print("\nNo data was aggregated. Cannot generate plot.")


if __name__ == "__main__":
    main()
