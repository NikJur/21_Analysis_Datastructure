import os
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda

"""
This script analyzes the "opening angle" of the RbsB protein from
molecular dynamics simulations, creating a collage plot that compares results
from different force fields.

This script is an adaptation of an older version, modified to work with a
new directory structure and produce a 1x3 collage plot.

Key Operations:
1.  Navigates the new directory structure to find PDB and XTC files for
    AMBER, CHARMM, and SIRAH force fields across multiple 'Take' runs.
2.  Calculates the opening angle over time for each simulation using MDAnalysis.
3.  Calculates a running average over a 0.05 µs (50 ns) window for each trajectory.
4.  Generates a 1-row, 3-column collage plot ('RbsB_Opening_Angle_Collage_Averaged.png').
    - Each column represents a force field.
    - Each subplot shows the running average for all 5 individual 'Take' runs.
    - A standard deviation envelope is overlaid on the 'Take' plots.
"""

# --- Configuration ---
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/"
FORCE_FIELD_CONFIG = {
    "20_AMBER": {"name": "AMBER", "col": 0},
    "12_AA":    {"name": "CHARMM", "col": 1},
    "13_SIRAH": {"name": "SIRAH", "col": 2}
}

# --- Simulation & Analysis Parameters ---
PDB_FILE = "RbsB_backbone_reference.pdb"
XTC_FILE = "RbsB_backbone_fitted.xtc"
PRIMARY_SET = [("LEU", 37, "CA"), ("ASP", 264, "CA"), ("GLN", 160, "CA")]
FALLBACK_SET = [("LEU", 62, "CA"), ("ASP", 289, "CA"), ("GLN", 185, "CA")]
TAKE_COUNT = 5
AVG_WINDOW_US = 0.05 # The desired averaging window in microseconds (50 ns).


def calculate_angle(atom1, atom2, atom3):
    """Calculates the angle between three MDAnalysis atom objects."""
    vec1 = atom1.position - atom2.position
    vec2 = atom3.position - atom2.position
    cos_theta = np.dot(vec1, vec2) / (np.linalg.norm(vec1) * np.linalg.norm(vec2))
    cos_theta = np.clip(cos_theta, -1.0, 1.0)
    return np.degrees(np.arccos(cos_theta))

def running_average(data, window_size):
    """Calculates a running average of 1D data."""
    if window_size <= 1: return data
    return np.convolve(data, np.ones(window_size)/window_size, mode='valid')

def process_simulation(directory, pdb_file, xtc_file, primary_set, fallback_set):
    """Processes a single simulation trajectory to calculate opening angles."""
    pdb_path = os.path.join(directory, pdb_file)
    xtc_path = os.path.join(directory, xtc_file)
    try:
        u = mda.Universe(pdb_path, xtc_path)
        protein = u.select_atoms("protein")
        try:
            atom1 = protein.select_atoms(f"resname {primary_set[0][0]} and resid {primary_set[0][1]} and name {primary_set[0][2]}")[0]
            atom2 = protein.select_atoms(f"resname {primary_set[1][0]} and resid {primary_set[1][1]} and name {primary_set[1][2]}")[0]
            atom3 = protein.select_atoms(f"resname {primary_set[2][0]} and resid {primary_set[2][1]} and name {primary_set[2][2]}")[0]
        except IndexError:
            print(f"  -> Primary atom set not found. Trying fallback.")
            atom1 = protein.select_atoms(f"resname {fallback_set[0][0]} and resid {fallback_set[0][1]} and name {fallback_set[0][2]}")[0]
            atom2 = protein.select_atoms(f"resname {fallback_set[1][0]} and resid {fallback_set[1][1]} and name {fallback_set[1][2]}")[0]
            atom3 = protein.select_atoms(f"resname {fallback_set[2][0]} and resid {fallback_set[2][1]} and name {fallback_set[2][2]}")[0]

        # Convert time from picoseconds to microseconds
        times = [ts.time / 1_000_000 for ts in u.trajectory]
        angles = [calculate_angle(atom1, atom2, atom3) for ts in u.trajectory]
        return np.array(times), np.array(angles)
    except Exception as e:
        print(f"  -> ERROR processing files in {directory}: {e}")
        return None, None

def plot_collage(all_results, window_size_frames):
    """Generates and saves the 1x3 collage plot."""
    fig, axes = plt.subplots(1, 3, figsize=(24, 7), sharey=True)
    axes = axes.flatten()

    reference_lines = [
        (113.05, 'purple', "1BA2_A (Open)"),
        (99.98, 'green', "1BA2_B"),
        (94.04, 'orange', "1URP"),
        (66.44, 'red', "2DRI (Closed)")
    ]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    for ax, field in zip(axes, col_order):
        if field not in all_results:
            ax.axis('off')
            continue

        all_takes_data = all_results[field]
        all_avg_angles = []
        avg_times = None

        # Plot individual Take averages
        for take, (times, angles) in all_takes_data.items():
            running_avg = running_average(angles, window_size_frames)
            current_times = times[:len(running_avg)]
            ax.plot(current_times, running_avg, label=take, alpha=0.5, linewidth=1.5)
            all_avg_angles.append(running_avg)
            if avg_times is None:
                avg_times = current_times

        # Plot std dev of the averaged curves
        if all_avg_angles:
            min_len = min(len(a) for a in all_avg_angles)
            all_avg_angles = [a[:min_len] for a in all_avg_angles]
            avg_times = avg_times[:min_len]

            mean_curve = np.mean(all_avg_angles, axis=0)
            std_curve = np.std(all_avg_angles, axis=0)

            # Draw the standard deviation envelope without the mean line
            ax.fill_between(avg_times, mean_curve - std_curve, mean_curve + std_curve, color='gray', alpha=0.4, label='Std. Dev.')

        for ref_angle, color, label in reference_lines:
            ax.axhline(ref_angle, color=color, linestyle="--", linewidth=2.0, label=label)

        ax.set_ylim(55, 125)
        ax.set_xlabel("Time (µs)", fontsize=14)
        ax.set_title(f"RbsB Opening Angle ({field})", fontsize=16)
        ax.tick_params(axis='both', which='major', labelsize=12)
        ax.grid(True, linestyle='--', alpha=0.6)

    axes[0].set_ylabel("Opening Angle (°)", fontsize=14)

    # Create a consolidated legend
    handles, labels = axes[0].get_legend_handles_labels()
    # Manually re-order if necessary, or create a custom legend order
    fig.legend(handles, labels, loc='upper right', fontsize=12)
    plt.tight_layout(rect=[0, 0, 0.88, 1]) # Adjust rect to make space for the legend

    output_filename = "RbsB_Opening_Angle_Collage_Averaged.png"
    plt.savefig(output_file_name, dpi=600)
    plt.close()
    print(f"\nCollage plot saved as {output_filename}")

def main():
    """Main function to drive data processing and plotting."""
    all_results = {}
    time_per_frame_us = None

    print("Starting analysis of RbsB Opening Angle...")
    for ff_folder, config in FORCE_FIELD_CONFIG.items():
        ff_name = config['name']
        print(f"\nProcessing Force Field: {ff_name}")

        current_path = os.path.join(BASE_DIR, ff_folder)
        if ff_folder == "12_AA":
            current_path = os.path.join(current_path, "1_monomer")

        ff_takes_data = {}
        for i in range(1, TAKE_COUNT + 1):
            take_folder_name = f"Take_{i}"
            take_path = os.path.join(current_path, take_folder_name)
            print(f"  Analyzing: {take_path}")

            if os.path.isdir(take_path):
                times, angles = process_simulation(take_path, PDB_FILE, XTC_FILE, PRIMARY_SET, FALLBACK_SET)
                if angles is not None:
                    ff_takes_data[take_folder_name] = (times, angles)
                    if time_per_frame_us is None and len(times) > 1:
                        # Calculate time step in microseconds
                        time_per_frame_us = times[1] - times[0]
            else:
                print(f"  -> Warning: Directory not found - {take_path}")

        if ff_takes_data:
            all_results[ff_name] = ff_takes_data

    if not all_results:
        print("\nNo data was processed. Cannot generate plot.")
        return

    # Calculate window size in frames for the averaging window
    if time_per_frame_us and time_per_frame_us > 0:
        window_size_frames = int(AVG_WINDOW_US / time_per_frame_us)
        print(f"\nCalculated running average window: {window_size_frames} frames for {AVG_WINDOW_US} µs.")
    else:
        print("\nCould not determine time per frame. Using default window of 50 frames.")
        window_size_frames = 50

    plot_collage(all_results, window_size_frames)

if __name__ == "__main__":
    main()