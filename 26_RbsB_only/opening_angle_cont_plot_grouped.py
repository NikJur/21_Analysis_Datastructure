import os
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda

def calculate_angle_from_atoms(atom1, atom2, atom3):
    coord1, coord2, coord3 = atom1.position, atom2.position, atom3.position
    vector1, vector2 = coord1 - coord2, coord3 - coord2
    cos_theta = np.dot(vector1, vector2) / (np.linalg.norm(vector1) * np.linalg.norm(vector2))
    return np.degrees(np.arccos(cos_theta))

def running_average(data, window_size=50):
    return np.convolve(data, np.ones(window_size)/window_size, mode='valid')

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
        times.append(ts.time / 1_000_000)  # Convert to µs
        angles.append(calculate_angle_from_atoms(atom1, atom2, atom3))

    return times, angles  # Return data instead of plotting

def plot_collage(all_results, output_file, averaged=False, all_references_lines=True):
    fig, axes = plt.subplots(6, 3, figsize=(18, 18), dpi=600)

    if all_references_lines==True:
        reference_lines = [
            (113.05, 'purple', "1BA2_A (Open)"),
            (99.98, 'green', "1BA2_B"),
            (94.04, 'orange', "1URP"),
            (66.44, 'red', "2DRI (Closed)")
        ]
    else:
        reference_lines = [
            (94.04, 'orange', "1URP"),
            (66.44, 'red', "2DRI (Closed)")
        ]

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    axes = axes.flatten()

    for i, protein in enumerate(row_order):
        for j, field in enumerate(col_order):
            ax = axes[i * 3 + j]
            key = (field, protein)
            if key in all_results:
                all_takes_data = all_results[key]
                all_angles = []
                all_times = None

                for take, (times, angles) in all_takes_data.items():
                    if averaged:
                        running_avg = running_average(angles)
                        ax.plot(times[:len(running_avg)], running_avg, label=take)
                        all_angles.append(running_avg)
                    else:
                        ax.plot(times, angles, label=take)
                    if all_times is None:
                        all_times = times[:len(running_avg)] if averaged else times

                if averaged and all_angles:
                    all_angles = np.array(all_angles)
                    mean_curve = np.mean(all_angles, axis=0)
                    std_curve = np.std(all_angles, axis=0)
                    ax.fill_between(all_times, mean_curve - std_curve, mean_curve + std_curve, color='gray', alpha=0.3)

                for ref_angle, color, label in reference_lines:
                    ax.axhline(ref_angle, color=color, linestyle="--", linewidth=1)

            ax.set_xticks(np.arange(0, 1.1, 0.2))  # in µs
            ax.set_ylim(55, 125)
            ax.set_xlabel("Time (µs)", fontsize=14)
            ax.set_ylabel("Opening Angle (°)", fontsize=14)
            ax.tick_params(axis='both', which='major', labelsize=12)
            ax.grid(True)
            ax.set_box_aspect(1 / 1.5)

    fig.subplots_adjust(hspace=0.5, wspace=0.2)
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
                        times, angles = process_xtc_and_pdb(subfolder_path, pdb_file, xtc_file, primary_set, fallback_set, chain_id="F")
                        all_takes_data[subfolder] = (times, angles)
                    except FileNotFoundError as e:
                        print(f"FileNotFoundError: {e}")
                    except Exception as e:
                        print(f"Unexpected error: {e}")

            if all_takes_data:
                all_results[(field, protein)] = all_takes_data

    import numpy as np

    if all_results:
        # Dictionary to store valid values and their timepoints
        valid_values = []

        # Store average values for each (field, protein) combination
        avg_values = {}

        # Loop through all trajectories
        for (field, protein), takes in all_results.items():
            combined_angles = []  # Collect angles from all Takes for last 600 ns
            combined_times = []  # Collect times to verify selection

            for take, (times, angles) in takes.items():
                # Select only the last 600 ns
                last_600_indices = [i for i, t in enumerate(times) if t >= (times[-1] - 600)]

                if last_600_indices:
                    combined_angles.extend([angles[i] for i in last_600_indices])
                    combined_times.extend([times[i] for i in last_600_indices])

                for i in range(len(angles) - 5):  # Ensure we can check 5 frames ahead
                    # Get the minimum of the current value and the next 5 frames
                    current_value = angles[i]
                    next_values = angles[i + 1:i + 6]  # Get next 5 frames

                    # Find the minimum value from the current frame and the next 4
                    min_value = min([current_value] + next_values)

                    # Store the minimum value along with the time and trajectory info
                    valid_values.append((min_value, times[i], field, protein, take, i))

            # Compute average and standard deviation for the last 600 ns
            if combined_angles:
                avg_angle = np.mean(combined_angles)
                std_angle = np.std(combined_angles)
                avg_values[(field, protein)] = (avg_angle, std_angle)

        # Print average opening angle and SD for each (field, protein)
        print("\nAverage Opening Angles for the Last 0.6 µs:")
        for (field, protein), (avg_angle, std_angle) in avg_values.items():
            print(f"{protein} ({field}): {avg_angle:.2f}° ± {std_angle:.2f}°")

        # Find the top 5 maximum values of the minimums from valid_values
        if valid_values:
            # Sort the valid_values list in descending order based on the minimum value
            valid_values.sort(key=lambda x: x[0], reverse=True)

            # Print the top 5 instances
            print("\nTop 5 maximum minimum values:")
            for i in range(min(3, len(valid_values))):
                min_value, min_time, field, protein, take, index = valid_values[i]
                print(f"{i + 1}. Value: {min_value:.2f}°")
                print(f"   Trajectory: {protein} ({field}), Take: {take}")
                print(f"   Frame: {index}, Time: {min_time:.2f} µs")
        else:
            print("No valid values found matching the criteria.")

        plot_collage(all_results, os.path.join(base_directory_half, "RbsB_Opening_Angle_Collage.png"))
        plot_collage(all_results, os.path.join(base_directory_half, "RbsB_Opening_Angle_Collage_Averaged.png"), averaged=True, all_references_lines=True)
        plot_collage(all_results, os.path.join(base_directory_half, "RbsB_Opening_Angle_Collage_Averaged_Only_1URPand2DRI_crystStrucLines.png"), averaged=True, all_references_lines=False)
