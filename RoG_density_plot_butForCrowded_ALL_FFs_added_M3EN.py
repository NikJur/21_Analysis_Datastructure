import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.pyplot import yticks

"""
This script analyzes Radius of Gyration (RoG) data for the RbsB protein
from molecular dynamics simulations across seven different force fields (both
All-Atom and Coarse-Grained).

It performs the following operations:
1.  Scans specific directory structures to find RoG data files ('RbsB_gyrate.xvg')
    for all configured force fields.
2.  Parses the '.xvg' files to extract the total Radius of Gyration value, which is
    the second column in the data section.
3.  Aggregates the data from all runs for each force field.
4.  Generates a single, publication-quality density plot ('RoG_RbsB_comparison.png')
    that overlays the RoG distributions for the different force fields, allowing for
    direct comparison. The M3EN force field is plotted opaquely on top.
5.  Includes reference RoG values from X-ray structures as vertical dashed lines on the plot.
"""

# --- Configuration ---

# Base directory where most of the force field folders are located.
# This path should be correct on the machine where the data is stored.
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/"

# Map folder names to the force field names for plotting.
# All force fields are now configured to use .xvg files.
# A 'custom_path' key has been added to handle directories outside the BASE_DIR structure.
FORCE_FIELD_CONFIG = {
    "20_AMBER":          {"name": "AMBER",  "uses_temp_folder": False},
    "12_AA":             {"name": "CHARMM", "uses_temp_folder": False},
    "13_SIRAH":          {"name": "SIRAH",  "uses_temp_folder": False},
    "9_Martini3":        {"name": "M3",     "uses_temp_folder": True},
    "10_Martini2_nonPW": {"name": "M2",     "uses_temp_folder": True},
    "11_Martini2_PW":    {"name": "M2PW",   "uses_temp_folder": True},
    # --- NEW ENTRY FOR M3EN ---
    # This entry uses a 'custom_path' because its directory is not inside BASE_DIR.
    "M3EN_custom":       {"name": "M3EN",   "custom_path": "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/9_Folder7_elasticNET/4_RbsB_elastic_net_edit/"}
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
    Generates and saves a single plot with overlaid RoG density histograms.
    The M3EN force field is plotted opaquely on top of the other transparent ones.

    Args:
        data_collection (dict): A dictionary where keys are force field names
                                and values are arrays of RoG data.
    """
    fig, ax = plt.subplots(figsize=(6, 4), dpi=600)

    # Color palette for all seven force fields
    colors = {
        'AMBER': 'olive', 'CHARMM': 'cyan', 'SIRAH': 'brown',
        'M3': 'magenta', 'M2': 'orange', 'M2PW': 'blue',
        'M3EN': 'black'
    }

    # Plot all force fields EXCEPT M3EN with transparency
    for force_field, data in data_collection.items():
        if force_field != 'M3EN' and data is not None and len(data) > 0:
            ax.hist(data, bins=50, density=True, alpha=0.2, color=colors.get(force_field, 'gray'), label=force_field, zorder=1)

    # Plot M3EN opaquely and on top of the others
    if 'M3EN' in data_collection:
        m3en_data = data_collection['M3EN']
        if m3en_data is not None and len(m3en_data) > 0:
            ax.hist(m3en_data, bins=50, density=True, alpha=0.9, color=colors.get('M3EN'), label='M3EN', zorder=10)

    # Add vertical dashed lines at reference X-ray structure RoG values
    ax.axvline(2.0891, color='purple', linestyle='--', label='1ba2_A X-ray')
    ax.axvline(2.0480, color='green', linestyle='--', label='1ba2_B X-ray')
    ax.axvline(2.0214, color='gold', linestyle='--', label='1urp X-ray')
    ax.axvline(1.9217, color='red', linestyle='--', label='2DRI X-ray')

    # --- Formatting (matches original user preference) ---
    ax.set_xlabel('Radius of Gyration (nm)', fontsize=16)
    ax.set_ylabel('Density', fontsize=16)
    # ax.set_title('RbsB Radius of Gyration Comparison', fontsize=16) # Title disabled
    ax.set_xlim(1.85, 2.20)
    ax.set_ylim(0, 55.0)
    ax.set_xticks(np.arange(1.85, 2.21, 0.1))
    ax.tick_params(axis='both', which='major', labelsize=16)
    ax.grid(True, linestyle='-', alpha=0.8)
    # ax.legend() # Legend disabled for cleaner publication-style plot

    # Save the figure with the new filename
    output_filename = "RoG_RbsB_comparison_All_FFs_added_M3EN.png"
    # plt.show()
    plt.savefig(output_filename, bbox_inches='tight')
    plt.close()
    print(f"\nComparative plot saved as {output_filename}")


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

        # --- MODIFIED PATH LOGIC ---
        # Construct the base path, checking for a custom path first.
        if 'custom_path' in config:
            # Use the specified custom path directly.
            current_path = config['custom_path']
        else:
            # Build the path from the BASE_DIR for standard force fields.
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
