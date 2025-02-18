import os
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda

def calculate_angle_from_atoms(atom1, atom2, atom3):
    coord1, coord2, coord3 = atom1.position, atom2.position, atom3.position
    vector1, vector2 = coord1 - coord2, coord3 - coord2
    cos_theta = np.dot(vector1, vector2) / (np.linalg.norm(vector1) * np.linalg.norm(vector2))
    return np.degrees(np.arccos(cos_theta))

def process_xtc_and_pdb(directory, pdb_file, xtc_file, primary_set, fallback_set, chain_id="H"):
    pdb_path, xtc_path = os.path.join(directory, pdb_file), os.path.join(directory, xtc_file)
    u = mda.Universe(pdb_path, xtc_path)
    chain = u.select_atoms("protein")

    try:
        atom1 = chain.select_atoms(f"resname {primary_set[0][0]} and resid {primary_set[0][1]} and name {primary_set[0][2]}")[0]
        atom2 = chain.select_atoms(f"resname {primary_set[1][0]} and resid {primary_set[1][1]} and name {primary_set[1][2]}")[0]
        atom3 = chain.select_atoms(f"resname {primary_set[2][0]} and resid {primary_set[2][1]} and name {primary_set[2][2]}")[0]
    except IndexError:
        print("Primary set not found. Using fallback set...")
        atom1 = chain.select_atoms(f"resname {fallback_set[0][0]} and resid {fallback_set[0][1]} and name {fallback_set[0][2]}")[0]
        atom2 = chain.select_atoms(f"resname {fallback_set[1][0]} and resid {fallback_set[1][1]} and name {fallback_set[1][2]}")[0]
        atom3 = chain.select_atoms(f"resname {fallback_set[2][0]} and resid {fallback_set[2][1]} and name {fallback_set[2][2]}")[0]

    times, angles = [], []
    for ts in u.trajectory:
        times.append(ts.time / 1000)  # Convert to ns
        angles.append(calculate_angle_from_atoms(atom1, atom2, atom3))

    return times, angles  # Return data instead of plotting


import matplotlib.pyplot as plt

def plot_collage(all_results, output_file):
    fig, axes = plt.subplots(6, 3, figsize=(14, 18), dpi=600)

    reference_lines = [
        (113.05, 'purple', "1BA2_A (Open)"),
        (99.98, 'green', "1BA2_B"),
        (94.04, 'orange', "1URP"),
        (66.44, 'red', "2DRI (Closed)")
    ]

    # Define row and column order
    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    # Flatten axes for easier access
    axes = axes.flatten()

    for i, protein in enumerate(row_order):  # Iterate over rows
        for j, field in enumerate(col_order):  # Iterate over columns
            ax = axes[i * 3 + j]  # Compute correct index

            # Get the data for this (protein, force field) combination
            key = (field, protein)
            if key in all_results:
                all_takes_data = all_results[key]

                for take, (times, angles) in all_takes_data.items():
                    ax.plot(times, angles, label=take)

                # Add reference lines
                for ref_angle, color, label in reference_lines:
                    ax.axhline(ref_angle, color=color, linestyle="--", linewidth=1)

            # Formatting
            # ax.set_title(f"{protein} - {field}", fontsize=10)
            ax.set_ylim(55, 125)
            ax.set_xlabel("Time (ns)", fontsize=9)
            ax.set_ylabel("Opening Angle (°)", fontsize=10)
            ax.grid()

    # fig.suptitle("RbsB Opening Angle Over Simulation Time", fontsize=14, fontweight="bold")

    # Adjust layout
    fig.subplots_adjust(hspace=0.4, wspace=0.8)

    plt.savefig(output_file, dpi=600)
    print(f"Collage plot saved: {output_file}")



if __name__ == "__main__":
    base_directory_half = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/"
    ForceFields = ["AMBER", "CHARMM", "SIRAH"]
    Proteins = ["2DRI", "AF", "2DRI_withRibose", "1urp_actual", "1ba2_A", "1ba2_B"]
    pdb_file = "md_0_1002ns.pdb"
    xtc_file = "md_noWater_PBC_unwrapped_1000FRAMES.xtc"

    primary_set = [("LEU", 37, "CA"), ("ASP", 264, "CA"), ("GLN", 160, "CA")]
    fallback_set = [("LEU", 62, "CA"), ("ASP", 289, "CA"), ("GLN", 185, "CA")]

    all_results = {}

    for field in ForceFields:
        for protein in Proteins:
            base_directory = os.path.join(base_directory_half, f"{protein}_{field}")
            if not os.path.exists(base_directory):
                print(f"Warning: Base directory not found: {base_directory}")
                continue

            all_takes_data = {}

            for subfolder in os.listdir(base_directory):
                subfolder_path = os.path.join(base_directory, subfolder)
                if os.path.isdir(subfolder_path) and subfolder.startswith("Take_"):
                    print(f"Processing: {subfolder_path}")
                    try:
                        times, angles = process_xtc_and_pdb(subfolder_path, pdb_file, xtc_file, primary_set,
                                                            fallback_set, chain_id="F")
                        all_takes_data[subfolder] = (times, angles)
                    except FileNotFoundError as e:
                        print(f"FileNotFoundError: {e}")
                    except Exception as e:
                        print(f"Unexpected error: {e}")

            if all_takes_data:
                all_results[(field, protein)] = all_takes_data  # Store instead of plotting

    # Generate the collage plot after collecting all data
    if all_results:
        output_file = os.path.join(base_directory_half, "RbsB_Opening_Angle_Collage.png")
        plot_collage(all_results, output_file)
