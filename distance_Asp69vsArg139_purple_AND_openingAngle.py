import os
import MDAnalysis as mda
import numpy as np
import matplotlib.pyplot as plt
from MDAnalysis.analysis import distances
import warnings

# --- Configuration ---
# This script combines two analyses for a single simulation run (Take_5 of AMBER).
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_5"

# --- Files for Distance Analysis ---
DIST_PDB_FILE = os.path.join(BASE_DIR, "md_0_1002ns.pdb")
DIST_XTC_FILE = os.path.join(BASE_DIR, "md_noWater_1000Frames_RbsB_centered.xtc")

# --- Files for Angle Analysis ---
ANGLE_PDB_FILE = os.path.join(BASE_DIR, "RbsB_backbone_reference.pdb")
ANGLE_XTC_FILE = os.path.join(BASE_DIR, "RbsB_backbone_fitted.xtc")

# --- Output ---
OUTPUT_PLOT_FILE = "distance_vs_angle_plot.svg"

# --- Selections for Distance Analysis (Asp69 & Arg139) ---
# Residue IDs: Asp69 -> 94, Arg139 -> 164
SELECTION_1 = "protein and chainid H and resid 94 and (name CB or name CG or name OD1 or name OD2)"
SELECTION_2 = "protein and chainid H and resid 164 and (name CB or name CG or name CD or name NE or name CZ or name NH1 or name NH2)"

# --- Selections for Angle Analysis ---
# Using the C-alpha atoms of three residues to define the angle.
PRIMARY_SET = [("LEU", 37, "CA"), ("ASP", 264, "CA"), ("GLN", 160, "CA")]
FALLBACK_SET = [("LEU", 62, "CA"), ("ASP", 289, "CA"), ("GLN", 185, "CA")]


# --- Helper & Analysis Functions ---

def analyze_distance(pdb_path, xtc_path):
    """
    This function loads a trajectory and calculates the distance between the
    sidechains of two specified residue groups over time.
    """
    print("--- Starting Distance Analysis ---")
    if not (os.path.exists(pdb_path) and os.path.exists(xtc_path)):
        print(f"Error: Input files not found for distance analysis.")
        return None, None

    print("Loading trajectory for distance calculation...")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        universe = mda.Universe(pdb_path, xtc_path)

    group1 = universe.select_atoms(SELECTION_1)
    group2 = universe.select_atoms(SELECTION_2)

    if len(group1) == 0 or len(group2) == 0:
        print("Error: Atom selections for distance calculation are empty.")
        return None, None

    print(f"Found {len(group1)} atoms for Asp94 and {len(group2)} atoms for Arg164.")

    times = []
    dist_data = []

    print(f"Analyzing {len(universe.trajectory)} frames...")
    for ts in universe.trajectory:
        com1 = group1.center_of_mass()
        com2 = group2.center_of_mass()
        current_distance = distances.distance_array(com1, com2, box=ts.dimensions)[0][0]

        times.append(ts.time)
        dist_data.append(current_distance)

    print("Distance analysis complete.")
    return np.array(times), np.array(dist_data)


def calculate_angle_helper(atom1, atom2, atom3):
    """This function calculates the angle (in degrees) between three MDAnalysis atom objects."""
    vec1 = atom1.position - atom2.position
    vec2 = atom3.position - atom2.position
    cos_theta = np.dot(vec1, vec2) / (np.linalg.norm(vec1) * np.linalg.norm(vec2))
    cos_theta = np.clip(cos_theta, -1.0, 1.0)
    return np.degrees(np.arccos(cos_theta))


def analyze_opening_angle(pdb_path, xtc_path):
    """
    This function loads a trajectory and calculates the opening angle defined
    by three residues over time. It processes every 10th frame to match the
    data frequency of other analyses.
    """
    print("\n--- Starting Opening Angle Analysis ---")
    if not (os.path.exists(pdb_path) and os.path.exists(xtc_path)):
        print(f"Error: Input files not found for angle analysis.")
        return None, None

    try:
        print("Loading trajectory for angle calculation...")
        u = mda.Universe(pdb_path, xtc_path)
        protein = u.select_atoms("protein")

        try:
            atom_set = PRIMARY_SET
            atom1 = \
            protein.select_atoms(f"resname {atom_set[0][0]} and resid {atom_set[0][1]} and name {atom_set[0][2]}")[0]
            atom2 = \
            protein.select_atoms(f"resname {atom_set[1][0]} and resid {atom_set[1][1]} and name {atom_set[1][2]}")[0]
            atom3 = \
            protein.select_atoms(f"resname {atom_set[2][0]} and resid {atom_set[2][1]} and name {atom_set[2][2]}")[0]
        except IndexError:
            print("Primary atom set not found. Trying fallback.")
            atom_set = FALLBACK_SET
            atom1 = \
            protein.select_atoms(f"resname {atom_set[0][0]} and resid {atom_set[0][1]} and name {atom_set[0][2]}")[0]
            atom2 = \
            protein.select_atoms(f"resname {atom_set[1][0]} and resid {atom_set[1][1]} and name {atom_set[1][2]}")[0]
            atom3 = \
            protein.select_atoms(f"resname {atom_set[2][0]} and resid {atom_set[2][1]} and name {atom_set[2][2]}")[0]

        print(
            f"Using residues {atom_set[0][0]}{atom_set[0][1]}, {atom_set[1][0]}{atom_set[1][1]}, and {atom_set[2][0]}{atom_set[2][1]} for angle.")

        times = []
        angles = []

        print(f"Analyzing {len(u.trajectory)} total frames...")
        print("Processing every 10th frame to match data frequency.")

        for ts in u.trajectory[::10]:
            times.append(ts.time)
            angles.append(calculate_angle_helper(atom1, atom2, atom3))

        print(f"Completed analysis of {len(angles)} frames for opening angle.")
        return np.array(times), np.array(angles)

    except Exception as e:
        print(f"An error occurred during angle analysis: {e}")
        return None, None


# --- Plotting Function ---

def plot_combined_results(times, distances, angles):
    """
    This function generates a plot with two y-axes to display distance
    and opening angle over time.
    """
    if times is None or distances is None or angles is None:
        print("\nSkipping plotting due to an error in the analysis phase.")
        return

    print("\n--- Generating Combined Plot ---")

    # Safety check: Truncate arrays to the same length in case of off-by-one errors.
    min_len = min(len(times), len(distances), len(angles))
    if len(times) != min_len or len(distances) != min_len or len(angles) != min_len:
        print(f"Notice: Truncating data arrays to the shortest length ({min_len} frames) for plotting.")
        times = times[:min_len]
        distances = distances[:min_len]
        angles = angles[:min_len]

    # Unit conversions for the plot.
    times_us = times / 1_000_000
    distances_nm = distances / 10.0

    # plt.style.use('seaborn-v0_8-whitegrid')
    fig, ax1 = plt.subplots(figsize=(10, 7))

    # --- Plot 1: Distance (Left Y-axis) - Now Black ---
    color1 = 'black'  # Swapped color
    ax1.set_xlabel(r'Time ($\mu$s)', fontsize=18)
    ax1.set_ylabel('Asp69-Arg139 Distance (nm)', fontsize=20, color=color1)
    ax1.plot(times_us, distances_nm, color=color1, lw=2, label='Asp69-Arg139 Distance')
    ax1.tick_params(axis='y', labelcolor=color1, labelsize=18)
    ax1.tick_params(axis='x', labelsize=18)
    ax1.set_ylim(0, 2.5)

    # --- Plot 2: Angle (Right Y-axis) - Now Purple ---
    ax2 = ax1.twinx()
    color2 = 'purple'  # Swapped color
    ax2.set_ylabel('Opening Angle (°)', fontsize=20, color=color2)
    ax2.plot(times_us, angles, color=color2, lw=2.5, linestyle='--', label='Opening Angle')
    ax2.tick_params(axis='y', labelcolor=color2, labelsize=18)
    ax2.set_ylim(55, 125)

    # Final plot adjustments.
    # ax1.set_title('RbsB: Sidechain Distance vs. Opening Angle', fontsize=20, fontweight='bold')
    ax1.set_xlim(left=0)
    fig.tight_layout()

    plt.savefig(OUTPUT_PLOT_FILE, dpi=600, bbox_inches='tight')
    print(f"\nPlot successfully saved to '{OUTPUT_PLOT_FILE}'")
    plt.show()


# --- Script Execution ---
if __name__ == "__main__":
    distance_times, distance_data = analyze_distance(DIST_PDB_FILE, DIST_XTC_FILE)
    angle_times, angle_data = analyze_opening_angle(ANGLE_PDB_FILE, ANGLE_XTC_FILE)

    plot_combined_results(distance_times, distance_data, angle_data)