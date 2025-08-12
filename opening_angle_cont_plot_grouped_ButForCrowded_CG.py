import os
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda

"""
This script analyzes the "opening angle" of the RbsB protein from
Coarse-Grained (CG) molecular dynamics simulations, creating a collage plot
that compares results from different Martini force fields.

Key Operations:
1.  Navigates a specific directory structure to find PDB and XTC files for
    M3, M2, and M2PW force fields across multiple 'Take' runs.
2.  Calculates the opening angle over time for each simulation using MDAnalysis.
    The atom selections are configured for Martini backbone (BB) beads.
3.  Calculates a running average over a 50 ns window for each trajectory. The window
    size in frames is calculated dynamically for each simulation to account for
    potential differences in output frequency.
4.  Generates a 1-row, 3-column collage plot ('RbsB_Opening_Angle_Collage_CG_Averaged.png').
    - Each column represents a force field (M3, M2, M2PW).
    - Each subplot shows the running average for all 5 individual 'Take' runs.
    - A standard deviation envelope is overlaid on the 'Take' plots.
"""

# --- Configuration ---
# NOTE: Please update BASE_DIR to your actual data directory path.
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/"
FORCE_FIELD_CONFIG = {
    "9_Martini3": {"name": "M3", "col": 0, "uses_temp_folder": True},
    "10_Martini2_nonPW": {"name": "M2", "col": 1, "uses_temp_folder": True},
    "11_Martini2_PW": {"name": "M2PW", "col": 2, "uses_temp_folder": True}
}
TEMP_FOLDER = "3_303K"

# --- Simulation & Analysis Parameters ---
PDB_FILE = "RbsB_backbone_reference_BB.pdb"
XTC_FILE = "RbsB_backbone_fitted.xtc"

# --- Atom Selections for Coarse-Grained Martini Models ---
# These selections use the backbone 'BB' bead name.
PRIMARY_SET = [("LEU", 37, "BB"), ("ASP", 264, "BB"), ("GLN", 160, "BB")]
FALLBACK_SET = [("LEU", 62, "BB"), ("ASP", 289, "BB"), ("GLN", 185, "BB")]

TAKE_COUNT = 5
AVG_WINDOW_US = 0.05  # The desired averaging window in microseconds (50 ns).


def calculate_angle(atom1, atom2, atom3):
    """
    Calculates the angle in degrees between three MDAnalysis atom objects.

    This function computes the angle formed by the vector from atom2 to atom1
    and the vector from atom2 to atom3.

    Args:
        atom1 (MDAnalysis.core.groups.Atom): The first atom.
        atom2 (MDAnalysis.core.groups.Atom): The vertex atom.
        atom3 (MDAnalysis.core.groups.Atom): The third atom.

    Returns:
        float: The calculated angle in degrees.
    """
    vec1 = atom1.position - atom2.position
    vec2 = atom3.position - atom2.position
    cos_theta = np.dot(vec1, vec2) / (np.linalg.norm(vec1) * np.linalg.norm(vec2))
    cos_theta = np.clip(cos_theta, -1.0, 1.0)  # Clamp value to avoid domain errors
    return np.degrees(np.arccos(cos_theta))


def running_average(data, window_size):
    """
    Calculates a running average of a 1D array using convolution.

    Args:
        data (np.ndarray): The 1D input data array.
        window_size (int): The number of data points to include in the average.

    Returns:
        np.ndarray: The array of running average values. The length will be
                    len(data) - window_size + 1.
    """
    if window_size <= 1: return data
    return np.convolve(data, np.ones(window_size) / window_size, mode='valid')


def process_simulation(directory, pdb_file, xtc_file, primary_set, fallback_set):
    """
    Processes a single simulation trajectory to calculate opening angles over time.

    It loads the PDB and XTC files, selects the three specified atoms (using a
    primary and fallback set), and calculates the angle for each frame.

    Args:
        directory (str): Path to the simulation 'Take' folder.
        pdb_file (str): Filename of the PDB structure file.
        xtc_file (str): Filename of the XTC trajectory file.
        primary_set (list): List of tuples for the primary atom selection.
        fallback_set (list): List of tuples for the fallback atom selection.

    Returns:
        A tuple of (times_in_us, angles_in_degrees), or (None, None) if an error occurs.
    """
    pdb_path = os.path.join(directory, pdb_file)
    xtc_path = os.path.join(directory, xtc_file)
    try:
        u = mda.Universe(pdb_path, xtc_path)
        protein = u.select_atoms("protein")
        try:
            # Attempt to select atoms using the primary set of definitions
            atom1 = protein.select_atoms(
                f"resname {primary_set[0][0]} and resid {primary_set[0][1]} and name {primary_set[0][2]}")[0]
            atom2 = protein.select_atoms(
                f"resname {primary_set[1][0]} and resid {primary_set[1][1]} and name {primary_set[1][2]}")[0]
            atom3 = protein.select_atoms(
                f"resname {primary_set[2][0]} and resid {primary_set[2][1]} and name {primary_set[2][2]}")[0]
        except IndexError:
            # If primary atoms are not found, try the fallback set
            print(f"  -> Primary atom set not found. Trying fallback.")
            atom1 = protein.select_atoms(
                f"resname {fallback_set[0][0]} and resid {fallback_set[0][1]} and name {fallback_set[0][2]}")[0]
            atom2 = protein.select_atoms(
                f"resname {fallback_set[1][0]} and resid {fallback_set[1][1]} and name {fallback_set[1][2]}")[0]
            atom3 = protein.select_atoms(
                f"resname {fallback_set[2][0]} and resid {fallback_set[2][1]} and name {fallback_set[2][2]}")[0]

        # Convert time from picoseconds to microseconds for the time axis
        times = [ts.time / 1_000_000 for ts in u.trajectory]
        angles = [calculate_angle(atom1, atom2, atom3) for ts in u.trajectory]
        return np.array(times), np.array(angles)
    except Exception as e:
        print(f"  -> ERROR processing files in {directory}: {e}")
        return None, None


def plot_collage(all_results):
    """
    Generates and saves the 1x3 collage plot for the CG force fields.

    Args:
        all_results (dict): A dictionary containing the angle data for each force field.
    """
    fig, axes = plt.subplots(1, 3, figsize=(18, 3), sharey=False)
    axes = axes.flatten()

    reference_lines = [
        (113.05, 'purple'),
        (99.98, 'green'),
        (94.04, 'orange'),
        (66.44, 'red')
    ]
    # Update the plot order to match the CG force fields
    col_order = ["M3", "M2", "M2PW"]

    for ax, field in zip(axes, col_order):
        ax.set_title(field, fontsize=16, weight='bold')
        if field not in all_results:
            ax.axis('off')
            continue

        all_takes_data = all_results[field]
        all_avg_angles = []
        avg_times = None

        # Plot individual Take averages
        for take, (times, angles) in all_takes_data.items():
            # Dynamically calculate the window size in frames for this specific trajectory
            window_size_frames = 50  # Default fallback
            if len(times) > 1:
                time_per_frame_us = times[1] - times[0]
                if time_per_frame_us > 0:
                    window_size_frames = int(AVG_WINDOW_US / time_per_frame_us)

            running_avg = running_average(angles, window_size_frames)
            current_times = times[:len(running_avg)]
            ax.plot(current_times, running_avg, linewidth=1.5)
            all_avg_angles.append(running_avg)
            if avg_times is None:
                avg_times = current_times

        # Plot standard deviation envelope of the averaged curves
        if all_avg_angles:
            min_len = min(len(a) for a in all_avg_angles)
            all_avg_angles = [a[:min_len] for a in all_avg_angles]
            avg_times = avg_times[:min_len]

            mean_curve = np.mean(all_avg_angles, axis=0)
            std_curve = np.std(all_avg_angles, axis=0)

            ax.fill_between(avg_times, mean_curve - std_curve, mean_curve + std_curve, color='gray', alpha=0.3)

        for ref_angle, color in reference_lines:
            ax.axhline(ref_angle, color=color, linestyle="--", linewidth=1.5)

        # Formatting for each subplot
        ax.set_ylim(55, 125)
        ax.set_xlim(0.0, 1.0)
        ax.set_xticks(np.arange(0, 1.1, 0.2))  # Set ticks from 0.0 to 1.0 every 0.2
        ax.set_xlabel("Time (µs)", fontsize=18)
        ax.set_ylabel("Opening Angle (°)", fontsize=18)
        ax.tick_params(axis='both', which='major', labelsize=14)
        ax.grid(True, linestyle='-', alpha=0.7)
        ax.set_box_aspect(1 / 1.5)

    plt.tight_layout()

    output_filename = "RbsB_Opening_Angle_Collage_CG_Averaged.png"
    plt.savefig(output_filename, dpi=600)
    plt.show()
    plt.close()
    print(f"\nCollage plot saved as {output_filename}")


def main():
    """Main function to drive data processing and plotting for CG FFs."""
    all_results = {}

    print("Starting analysis of RbsB Opening Angle for CG Force Fields...")
    for ff_folder, config in FORCE_FIELD_CONFIG.items():
        ff_name = config['name']
        print(f"\nProcessing Force Field: {ff_name}")

        # Construct the base path, including the temperature sub-folder for CG models
        current_path = os.path.join(BASE_DIR, ff_folder)
        if config.get('uses_temp_folder', False):
            current_path = os.path.join(current_path, TEMP_FOLDER)

        ff_takes_data = {}
        for i in range(1, TAKE_COUNT + 1):
            take_folder_name = f"Take_{i}"
            take_path = os.path.join(current_path, take_folder_name)
            print(f"  Analyzing: {take_path}")

            if os.path.isdir(take_path):
                times, angles = process_simulation(take_path, PDB_FILE, XTC_FILE, PRIMARY_SET, FALLBACK_SET)
                if angles is not None:
                    ff_takes_data[take_folder_name] = (times, angles)
            else:
                print(f"  -> Warning: Directory not found - {take_path}")

        if ff_takes_data:
            all_results[ff_name] = ff_takes_data

    if not all_results:
        print("\nNo data was processed. Cannot generate plot.")
        return

    plot_collage(all_results)


if __name__ == "__main__":
    main()
