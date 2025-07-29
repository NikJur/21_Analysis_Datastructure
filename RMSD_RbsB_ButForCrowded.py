import os
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda
from MDAnalysis.analysis import rms

"""
This script analyzes the Root Mean Square Deviation (RMSD) of the RbsB protein
from molecular dynamics simulations. It creates a collage plot that compares
raw, unaveraged results from different force fields.

This script is an adaptation of a previous version, modified to:
- Calculate RMSD in nanometers (nm).
- Plot the raw, frame-by-frame RMSD data without any averaging.
- Produce a 1x3 collage plot ('RbsB_RMSD_Collage_Raw.png').

Key Operations:
1.  Navigates the new directory structure to find PDB and XTC files for
    AMBER, CHARMM, and SIRAH force fields across multiple 'Take' runs.
2.  Calculates the backbone RMSD (in nm) over time for each simulation
    using MDAnalysis. The first frame of the PDB is used as the reference.
3.  Generates a 1-row, 3-column collage plot.
    - Each column represents a force field.
    - Each subplot shows the raw RMSD trajectories for all 5 'Take' runs.
    - Dashed horizontal lines indicate RMSD values from X-ray structures.
"""

# --- Configuration ---
# NOTE: Please update BASE_DIR to your actual data directory path.
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/"
FORCE_FIELD_CONFIG = {
    "20_AMBER": {"name": "AMBER", "col": 0},
    "12_AA": {"name": "CHARMM", "col": 1},
    "13_SIRAH": {"name": "SIRAH", "col": 2}
}

# --- Simulation & Analysis Parameters ---
PDB_FILE = "RbsB_backbone_reference.pdb"
XTC_FILE = "RbsB_backbone_fitted.xtc"
TAKE_COUNT = 5


def process_simulation_for_rmsd(directory, pdb_file, xtc_file):
    """
    Processes a single simulation trajectory to calculate backbone RMSD.
    The first frame of the PDB file is used as the reference.

    Args:
        directory (str): Path to the directory containing simulation files.
        pdb_file (str): Name of the PDB structure/topology file.
        xtc_file (str): Name of the XTC trajectory file.

    Returns:
        A tuple containing the time array (in µs) and the RMSD array (in nm),
        or (None, None) if an error occurs.
    """
    pdb_path = os.path.join(directory, pdb_file)
    xtc_path = os.path.join(directory, xtc_file)

    try:
        # Load the reference structure (first frame of the PDB)
        ref = mda.Universe(pdb_path)
        # Load the trajectory
        u = mda.Universe(pdb_path, xtc_path)

        # Initialize and run the RMSD analysis.
        # This aligns the trajectory to the reference based on the 'backbone'
        # selection and calculates the RMSD for the same selection.
        rmsd_analysis = rms.RMSD(u, ref, select='backbone', groupselections=['backbone'])
        rmsd_analysis.run()

        # Extract the results array: [frame, time_ps, RMSD_Å]
        results = rmsd_analysis.results.rmsd

        # Convert time from picoseconds to microseconds
        times_us = results[:, 1] / 1_000_000
        # Get RMSD values (in Ångstroms) and convert to nanometers
        rmsd_values_nm = results[:, 2] / 10.0

        return times_us, rmsd_values_nm

    except Exception as e:
        print(f"  -> ERROR processing files in {directory}: {e}")
        return None, None


def plot_collage(all_results):
    """
    Generates and saves the 1x3 collage plot for the raw RMSD data.

    Args:
        all_results (dict): A dictionary containing the processed RMSD data,
                            keyed by force field name.
    """
    fig, axes = plt.subplots(1, 3, figsize=(18, 3), sharey=False) # sharey is now feasible
    axes = axes.flatten()

    col_order = ["AMBER", "CHARMM", "SIRAH"]

    for ax, field in zip(axes, col_order):
        if field not in all_results:
            ax.axis('off')  # Hide subplot if no data is available
            continue

        all_takes_data = all_results[field]

        # Plot raw RMSD data for each 'Take'
        for take, (times, rmsds_nm) in all_takes_data.items():
            # Plotting raw data directly, without any averaging
            ax.plot(times, rmsds_nm, linewidth=0.8, alpha=1.0) # Thinner line for clarity

        # Add dashed horizontal lines at X-ray structure values
        ax.axhline(0.6137, color='purple', linestyle='--')
        ax.axhline(0.4827, color='green', linestyle='--')
        ax.axhline(0.4053, color='orange', linestyle='--')
        ax.axhline(0.0676, color='red', linestyle='--')

        # --- Plot Formatting ---
        ax.set_ylim(0, 1.0)
        ax.set_xlim(-0.04, 1.04)
        ax.set_xticks(np.arange(0, 1.1, 0.2))
        ax.set_xlabel("Time (µs)", fontsize=18)
        ax.set_ylabel("RMSD (nm)", fontsize=18)
        ax.tick_params(axis='both', which='major', labelsize=14)
        ax.grid(True, linestyle='--', alpha=0.6)
        ax.set_box_aspect(1 / 1.5)

    plt.tight_layout(pad=1.0, w_pad=1.0)

    output_filename = "RbsB_RMSD_Collage_Raw.png"
    plt.savefig(output_filename, dpi=600, bbox_inches='tight')
    plt.show()
    plt.close()

    print(f"\nCollage plot saved as {output_filename}")


def main():
    """
    Main function to drive the raw RMSD data processing and plotting.
    """
    all_results = {}

    print("Starting analysis of RbsB RMSD (raw data)...")
    for ff_folder, config in FORCE_FIELD_CONFIG.items():
        ff_name = config['name']
        print(f"\nProcessing Force Field: {ff_name}")

        # Handle specific subdirectory for CHARMM force field
        current_path = os.path.join(BASE_DIR, ff_folder)
        if ff_folder == "12_AA":
            current_path = os.path.join(current_path, "1_monomer")

        ff_takes_data = {}
        for i in range(1, TAKE_COUNT + 1):
            take_folder_name = f"Take_{i}"
            take_path = os.path.join(current_path, take_folder_name)
            print(f"  Analyzing: {take_path}")

            if os.path.isdir(take_path):
                # Process the simulation to get raw RMSD data
                times, rmsds_nm = process_simulation_for_rmsd(take_path, PDB_FILE, XTC_FILE)
                if rmsds_nm is not None:
                    ff_takes_data[take_folder_name] = (times, rmsds_nm)
            else:
                print(f"  -> Warning: Directory not found - {take_path}")

        if ff_takes_data:
            all_results[ff_name] = ff_takes_data

    if not all_results:
        print("\nNo data was processed. Cannot generate plot.")
        return

    # Generate the final collage plot with the raw data
    plot_collage(all_results)


if __name__ == "__main__":
    main()
