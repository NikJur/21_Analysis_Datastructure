"""
Python script to analyze a molecular dynamics trajectory using MDAnalysis.

This script is designed to be compatible with older versions of MDAnalysis
that do not support the 'sidechain' selection keyword.

It calculates and plots the distance between the sidechains of
two specified residues (Asp69 and Arg139, which are resid 94 and 164
in the PDB) in a protein over time.

Note: This script now points to the centered trajectory file to ensure
correct PBC handling.
"""
import os
import MDAnalysis as mda
import numpy as np
import matplotlib.pyplot as plt
from MDAnalysis.analysis import distances
import warnings

# --- Configuration ---
# Define the directory path where the input files are located.
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_5"

# Define the file paths using the base directory.
PDB_FILE = os.path.join(BASE_DIR, "md_0_1002ns.pdb")
# --- UPDATED --- Using the centered trajectory file provided by the user.
XTC_FILE = os.path.join(BASE_DIR, "md_noWater_1000Frames_RbsB_centered.xtc")

# The output plot will be saved in the directory from which the script is executed.
# --- UPDATED --- Saving as SVG for scalable vector graphics.
OUTPUT_PLOT_FILE = "asp69_arg139_distance_vs_time.svg"

# --- Selections (compatible with older MDAnalysis versions) ---
# Selections updated with the correct residue IDs discovered from VMD.
# Asp69 -> resid 94
# Arg139 -> resid 164
SELECTION_1 = "protein and chainid H and resid 94 and (name CB or name CG or name OD1 or name OD2)"
SELECTION_2 = "protein and chainid H and resid 164 and (name CB or name CG or name CD or name NE or name CZ or name NH1 or name NH2)"


# --- Main Analysis ---
def analyze_distance(pdb_path, xtc_path):
    """
    Loads trajectory data and calculates the distance between two selections.
    """
    # Check if input files exist
    if not os.path.exists(pdb_path):
        print(f"Error: PDB file not found at '{pdb_path}'")
        return None, None
    if not os.path.exists(xtc_path):
        print(f"Error: XTC file not found at '{xtc_path}'")
        return None, None

    print("Loading trajectory...")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        universe = mda.Universe(pdb_path, xtc_path)

    print("\nSetting up selections for resid 94 and 164 on chain H...")
    group1 = universe.select_atoms(SELECTION_1)
    group2 = universe.select_atoms(SELECTION_2)

    # Check if final sidechain selections are valid
    if len(group1) == 0:
        print(f"Error: Selection 1 ('{SELECTION_1}') resulted in 0 atoms.")
        return None, None
    if len(group2) == 0:
        print(f"Error: Selection 2 ('{SELECTION_2}') resulted in 0 atoms.")
        return None, None

    print(f"Found {len(group1)} atoms for Asp94 sidechain.")
    print(f"Found {len(group2)} atoms for Arg164 sidechain.")

    # Prepare lists to store time and distance data
    times = []
    dist_data = []

    n_frames = len(universe.trajectory)
    print(f"Analyzing {n_frames} frames...")

    # Iterate through each frame of the trajectory
    for i, ts in enumerate(universe.trajectory):
        # With a centered trajectory, the previous fix is still safe,
        # but the core calculation is now more robust.
        com1 = group1.center_of_mass()
        com2 = group2.center_of_mass()

        current_distance = distances.distance_array(com1, com2, box=ts.dimensions)[0][0]
        times.append(ts.time)
        dist_data.append(current_distance)

        # Print progress
        if (i + 1) % 100 == 0:
            print(f"  Processed frame {i + 1}/{n_frames}")

    print("Analysis complete.")
    return np.array(times), np.array(dist_data)


def plot_results(times, distances):
    """
    Plots the distance vs. time data and saves it to a file.
    """
    if times is None or distances is None:
        print("Skipping plotting due to analysis error.")
        return

    print("Generating plot...")
    times_us = times / 1_000_000
    distances_nm = distances / 10.0

    plt.style.use('seaborn-v0_8-whitegrid')
    # --- UPDATED --- Set a square figure size
    fig, ax = plt.subplots(figsize=(10, 10))

    # --- UPDATED --- Changed color to purple, removed label as there is no legend
    ax.plot(times_us, distances_nm, lw=2, color='purple')

    # --- UPDATED --- New title and increased font size
    ax.set_title('Distance between Asp69 and Arg139', fontsize=20, fontweight='bold')

    # --- UPDATED --- Increased font size for axis labels
    ax.set_xlabel(r'Time ($\mu$s)', fontsize=16)
    ax.set_ylabel('Distance (nm)', fontsize=16)

    # --- UPDATED --- Removed legend
    # ax.legend(loc='best')

    ax.set_xlim(left=0)
    # --- UPDATED --- Set y-axis limits from 0 to 2.5
    ax.set_ylim(0, 2.5)

    # --- UPDATED --- Increased font size for tick labels
    ax.tick_params(axis='both', which='major', labelsize=14)

    # Save the figure to a file
    plt.savefig(OUTPUT_PLOT_FILE, dpi=300, bbox_inches='tight')
    print(f"\nPlot saved to '{OUTPUT_PLOT_FILE}'")

    # --- UPDATED --- Added show() to display the plot in an interactive session
    # This may need to be commented out when running on a remote server without a display.
    plt.show()


# --- Script Execution ---
if __name__ == "__main__":
    times_data, distance_data = analyze_distance(PDB_FILE, XTC_FILE)
    plot_results(times_data, distance_data)
