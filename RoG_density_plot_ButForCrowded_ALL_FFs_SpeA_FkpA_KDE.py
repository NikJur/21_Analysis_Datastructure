import os
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns  # <-- Added for KDE plots
from matplotlib.ticker import FormatStrFormatter

"""
This script analyzes Radius of Gyration (RoG) data for specified proteins
(e.g., SpeA, FkpA) from molecular dynamics simulations across six different
force fields (both All-Atom and Coarse-Grained).

It performs the following operations:
1.  Scans a specific directory structure to find RoG data files.
2.  Parses '.xvg' and '.dat' files to extract the total Radius of Gyration value.
3.  Aggregates data from all simulation replicas for each force field.
4.  Generates two types of plots:
    a. A summary KDE (Kernel Density Estimation) plot comparing all force 
       fields overlaid on a single axis for each protein.
    b. A detailed set of plots (one per protein) showing the aggregated RoG
       KDE distribution for each force field in its own dedicated subplot,
       using a specific, predefined layout.
"""

# --- Configuration ---

# Base directory where the force field folders are located.
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/"

# Configuration for proteins to be analyzed.
PROTEIN_CONFIG = {
    "SpeA": {
        "xray_refs": {}
    },
    "FkpA": {
        "xray_refs": {},
        "xticks": [2.0, 3.0, 4.0],
        "xlim": [1.8, 4.2],
        "xtick_format": "%.1f",
        "ytick_format": "%.1f"  # <-- Added y-axis format control
    }
}

# Map folder names to the force field names for plotting.
FORCE_FIELD_CONFIG = {
    "20_AMBER": {"name": "AMBER", "uses_temp_folder": False},
    "12_AA": {"name": "CHARMM", "uses_temp_folder": False},
    "13_SIRAH": {"name": "SIRAH hybrid", "uses_temp_folder": False},
    "9_Martini3": {"name": "M3", "uses_temp_folder": True},
    "10_Martini2_nonPW": {"name": "M2", "uses_temp_folder": True},
    "11_Martini2_PW": {"name": "M2PW", "uses_temp_folder": True}
}

# Color palette for use in both plotting functions
COLORS = {
    'AMBER': 'olive', 'CHARMM': 'cyan', 'SIRAH hybrid': 'brown',
    'M3': 'magenta', 'M2': 'orange', 'M2PW': 'blue'
}

# Define the specific order for subplots
PLOT_ORDER = ['AMBER', 'CHARMM', 'SIRAH hybrid', 'M3', 'M2', 'M2PW']


# Number of simulation runs to look for in each force field directory.
TAKE_COUNT = 5
TEMP_FOLDER = "3_303K"


# --- Core Functions ---

def load_rog_data(filename):
    """
    Loads Radius of Gyration data from a GROMACS .xvg or a single-column .dat file.
    It automatically determines the correct column to use and converts .dat files
    from Angstrom to nm.

    Args:
        filename (str): The path to the data file (.xvg or .dat).

    Returns:
        numpy.ndarray: A 1D array of RoG values in nm, or None if an error occurs.
    """
    try:
        if filename.endswith('.xvg'):
            use_cols = (1,)
            data = np.loadtxt(filename, comments=['@', '#'], usecols=use_cols)
        elif filename.endswith('.dat'):
            use_cols = (0,)
            data = np.loadtxt(filename, comments=['@', '#'], usecols=use_cols)
            data *= 0.1 # Convert Angstrom to nm
        else:
            return None
        return data
    except (ValueError, IndexError) as e:
        print(f"Error loading data from {filename}: {e}")
        return None
    except FileNotFoundError:
        return None


def plot_protein_rog_densities(protein_data_collection):
    """
    Generates a summary figure with overlaid RoG KDE (Kernel Density Estimation)
    plots and returns the axis limits used for each protein's subplot.

    Args:
        protein_data_collection (dict): Data structured as {protein: {force_field: data_array}}.

    Returns:
        dict: A dictionary of axis limits for each protein, e.g.,
              {'SpeA': {'xlim': (2.5, 3.3), 'ylim': (0, 11.0)}}.
    """
    num_proteins = len(protein_data_collection)
    fig, axes = plt.subplots(
        nrows=num_proteins, ncols=1, figsize=(6, 4 * num_proteins),
        dpi=600, sharex=False
    )
    if num_proteins == 1:
        axes = [axes]

    axis_limits = {} # Dictionary to store the final axis limits

    for i, (protein_name, data_collection) in enumerate(protein_data_collection.items()):
        ax = axes[i]
        for force_field, data in data_collection.items():
            if data is not None and len(data) > 0:
                # --- MODIFIED: Replaced hist with kdeplot ---
                sns.kdeplot(
                    data,
                    ax=ax,
                    color=COLORS.get(force_field, 'gray'),
                    label=force_field,
                    alpha=0.4,      # Controls fill transparency
                    fill=True,      # Fills the area under the curve
                    bw_adjust=0.5,  # Controls smoothness (0.5 = more detail)
                    linewidth=1.0   # Explicitly set line width
                )
                # ---------------------------------------------

        protein_plot_config = PROTEIN_CONFIG.get(protein_name, {})
        ax.set_ylabel('Density', fontsize=22)
        ax.set_title(f'Protein: {protein_name}', fontsize=24)

        if "xticks" in protein_plot_config:
            ax.set_xticks(protein_plot_config["xticks"])
        if "xlim" in protein_plot_config:
            ax.set_xlim(protein_plot_config["xlim"])

        # Format x-axis if specified
        if "xtick_format" in protein_plot_config:
            formatter = FormatStrFormatter(protein_plot_config["xtick_format"])
            ax.xaxis.set_major_formatter(formatter)

        # Format y-axis if specified
        if "ytick_format" in protein_plot_config:
            formatter = FormatStrFormatter(protein_plot_config["ytick_format"])
            ax.yaxis.set_major_formatter(formatter)

        ax.tick_params(axis='both', which='major', labelsize=20)
        ax.grid(True, linestyle='-', alpha=0.8)

        # Store the calculated axis limits for this subplot
        axis_limits[protein_name] = {'xlim': ax.get_xlim(), 'ylim': ax.get_ylim()}

    axes[-1].set_xlabel('Radius of Gyration (nm)', fontsize=22)
    plt.tight_layout()
    output_filename = "RoG_Protein_comparison_All_FFs.png"
    plt.savefig(output_filename, bbox_inches='tight')
    plt.close()
    print(f"\nComparative density plot saved as {output_filename}")
    return axis_limits


def plot_per_forcefield_distributions(all_protein_data, axis_limits):
    """
    Generates a figure for each protein showing the RoG KDE (Kernel Density
    Estimation) plot for each force field in its own subplot, using a
    predefined 2x3 layout.

    Args:
        all_protein_data (dict): Data structured as {protein: {force_field: data_array}}.
        axis_limits (dict): A dictionary with the x and y limits for each protein plot.
    """
    for protein_name, data_collection in all_protein_data.items():
        fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(14, 8), dpi=300)
        axes = axes.flatten()

        fig.suptitle(f'Per-Force-Field RoG Distributions for {protein_name}', fontsize=22)

        limits = axis_limits.get(protein_name)
        if not limits:
            print(f"Warning: No axis limits found for {protein_name}. Skipping detailed plot.")
            continue

        for i, ff_name in enumerate(PLOT_ORDER):
            ax = axes[i]
            aggregated_data = data_collection.get(ff_name)

            if aggregated_data is not None:
                # --- MODIFIED: Replaced hist with kdeplot ---
                sns.kdeplot(
                    aggregated_data,
                    ax=ax,
                    color=COLORS.get(ff_name, 'gray'),
                    alpha=0.4,      # Controls fill transparency
                    fill=True,      # Fills the area under the curve
                    bw_adjust=0.5,  # Controls smoothness (must match other plot)
                    linewidth=1.0   # Explicitly set line width
                )
                # ---------------------------------------------

            ax.set_title(ff_name, fontsize=16, fontweight='bold')
            ax.grid(True, linestyle='-', alpha=0.8)
            ax.set_xlim(limits['xlim'])
            ax.set_ylim(limits['ylim'])
            ax.tick_params(axis='both', which='major', labelsize=12)

            # Apply specific formatting from config to the detailed plots as well
            protein_plot_config = PROTEIN_CONFIG.get(protein_name, {})
            if "xtick_format" in protein_plot_config:
                formatter = FormatStrFormatter(protein_plot_config["xtick_format"])
                ax.xaxis.set_major_formatter(formatter)
            if "ytick_format" in protein_plot_config:
                formatter = FormatStrFormatter(protein_plot_config["ytick_format"])
                ax.yaxis.set_major_formatter(formatter)

            if i % 3 == 0:  # First column
                ax.set_ylabel('Density', fontsize=14)
            if i >= 3:  # Bottom row
                ax.set_xlabel('RoG (nm)', fontsize=14)

        plt.tight_layout(rect=[0, 0, 1, 0.96])
        output_filename = f"Per_FF_RoG_Distributions_{protein_name}.png"
        plt.savefig(output_filename)
        plt.close()
        print(f"Per-force-field distribution plot saved as {output_filename}")


def main():
    """
    Main function to drive the data loading, processing, and plotting.
    """
    all_protein_data = {}
    print("Starting analysis of Radius of Gyration...")

    for protein_name in PROTEIN_CONFIG.keys():
        print(f"\n===== Processing Protein: {protein_name} =====")
        aggregated_data_per_ff = {}

        for ff_folder, config in FORCE_FIELD_CONFIG.items():
            ff_name = config['name']
            ff_data_aggregated = []
            print(f"\n-- Processing Force Field: {ff_name} --")

            current_path = os.path.join(BASE_DIR, ff_folder)
            if ff_folder == "12_AA":
                current_path = os.path.join(current_path, "1_monomer")
            if config.get('uses_temp_folder', False):
                current_path = os.path.join(current_path, TEMP_FOLDER)

            for i in range(1, TAKE_COUNT + 1):
                take_folder = f"Take_{i}"
                base_path = os.path.join(current_path, take_folder)
                xvg_filepath = os.path.join(base_path, f"{protein_name}_gyrate.xvg")
                dat_filepath = os.path.join(base_path, f"{protein_name}_gyrate.dat")

                filepath_to_load = None
                if os.path.exists(xvg_filepath):
                    filepath_to_load = xvg_filepath
                elif protein_name == "SpeA" and os.path.exists(dat_filepath):
                    filepath_to_load = dat_filepath

                if filepath_to_load:
                    data = load_rog_data(filepath_to_load)
                    if data is not None:
                        print(f"  Loading data from: {filepath_to_load}")
                        ff_data_aggregated.extend(data)
                else:
                    print(f"  Warning: No suitable data file found in {base_path} for {protein_name}")

            if ff_data_aggregated:
                aggregated_data_per_ff[ff_name] = np.array(ff_data_aggregated)
                print(f"  -> Successfully aggregated {len(ff_data_aggregated)} data points for {ff_name}.")
            else:
                print(f"  -> No data found for {ff_name}.")

        if aggregated_data_per_ff:
            all_protein_data[protein_name] = aggregated_data_per_ff

    if all_protein_data:
        # Generate the main comparison plot and get its axis limits
        plot_limits = plot_protein_rog_densities(all_protein_data)
        # Pass the limits to the detailed plot function for consistency
        plot_per_forcefield_distributions(all_protein_data, plot_limits)
    else:
        print("\nNo data was aggregated for any protein. Cannot generate plot.")


if __name__ == "__main__":
    main()