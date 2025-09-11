import os
import yaml  # You may need to 'pip install PyYAML'
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda

"""
This script analyzes the angle of FkpA from MD simulations.

This final version dynamically reads the chain ID for FkpA from a
'protein_names.yaml' file and uses the correct backbone atom name ('CA' or 'BB')
and residue IDs for each force field type (All-Atom vs. Coarse-Grained).

Key Operations:
1.  For each force field, it locates and parses 'protein_names.yaml'.
2.  It finds the chain ID corresponding to 'FkpA'.
3.  It uses the correct residue IDs and backbone atom name for precise selection.
4.  Calculates the angle trajectory and running average.
5.  Generates a 2x3 collage plot with axis labels on every subplot.
"""

# --- Configuration ---
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/"
PROTEIN_NAME = "FkpA"

FORCE_FIELD_CONFIG = {
    "20_AMBER": {"name": "AMBER", "uses_temp_folder": False, "row": 0, "col": 0, "atom_name": "CA",
                 "resids": [136, 116, 100]},
    "12_AA": {"name": "CHARMM", "uses_temp_folder": False, "row": 0, "col": 1, "atom_name": "CA",
              "resids": [136, 116, 100]},
    "13_SIRAH": {"name": "SIRAH hybrid", "uses_temp_folder": False, "row": 0, "col": 2, "atom_name": "CA",
                 "resids": [136, 116, 100]},
    "9_Martini3": {"name": "M3", "uses_temp_folder": True, "row": 1, "col": 0, "atom_name": "BB",
                   "resids": [111, 91, 75]},
    "10_Martini2_nonPW": {"name": "M2", "uses_temp_folder": True, "row": 1, "col": 1, "atom_name": "BB",
                          "resids": [111, 91, 75]},
    "11_Martini2_PW": {"name": "M2PW", "uses_temp_folder": True, "row": 1, "col": 2, "atom_name": "BB",
                       "resids": [111, 91, 75]}
}

# --- Simulation & Analysis Parameters ---
TAKE_COUNT = 5
TEMP_FOLDER = "3_303K"
AVG_WINDOW_US = 0.05


def get_chain_id_from_yaml(yaml_path, target_protein_name):
    """Loads a YAML file, finds a protein by name, and returns its chain ID."""
    try:
        with open(yaml_path, 'r') as f:
            data = yaml.safe_load(f)
        chain_labels = data.get('chain_labels', {})
        for chain, protein in chain_labels.items():
            if protein == target_protein_name: return chain
        print(f"    -> Warning: Protein '{target_protein_name}' not found in {yaml_path}")
        return None
    except FileNotFoundError:
        print(f"    -> FATAL: YAML file not found at {yaml_path}")
        return None
    except yaml.YAMLError as e:
        print(f"    -> FATAL: Error parsing YAML file {yaml_path}: {e}")
        return None


def calculate_angle(atom1, atom2, atom3):
    """Calculates the angle in degrees between three MDAnalysis atom objects."""
    vec1 = atom1.position - atom2.position
    vec2 = atom3.position - atom2.position
    cos_theta = np.dot(vec1, vec2) / (np.linalg.norm(vec1) * np.linalg.norm(vec2))
    cos_theta = np.clip(cos_theta, -1.0, 1.0)
    return np.degrees(np.arccos(cos_theta))


def running_average(data, window_size):
    """Calculates a running average on a 1D numpy array."""
    if window_size <= 1: return data
    return np.convolve(data, np.ones(window_size) / window_size, mode='valid')


def process_simulation(pdb_path, xtc_path, chain_id, resid_list, atom_name):
    """Loads a simulation and calculates the angle trajectory, printing discovered resnames."""
    try:
        universe = mda.Universe(pdb_path, xtc_path)
        selections, local_discoveries = [], []
        for resid in resid_list:
            selection_str = f"chainID {chain_id} and resid {resid} and name {atom_name}"
            atom_group = universe.select_atoms(selection_str)
            if len(atom_group) == 0:
                print(f"    -> ERROR: Cannot find atom matching '{selection_str}' in {os.path.basename(pdb_path)}.")
                return None
            atom = atom_group[0]
            selections.append(atom)
            local_discoveries.append(f"Resid {resid} is '{atom.resname}'")

        print(f"    -> On chain {chain_id}, found: " + ", ".join(local_discoveries))
        atom1, atom2, atom3 = selections
        times_in_us = np.array([ts.time / 1_000_000 for ts in universe.trajectory])
        angles_in_deg = np.array([calculate_angle(atom1, atom2, atom3) for ts in universe.trajectory])
        return (times_in_us, angles_in_deg)
    except Exception as e:
        print(f"    -> ERROR processing files {pdb_path} / {xtc_path}: {e}")
        return None


def plot_angle_collage(all_results, window_size_frames):
    """Generates and saves the 2x3 collage plot of angle distributions."""
    fig, axes = plt.subplots(2, 3, figsize=(20, 12), sharex=False, sharey=False, dpi=600)
    axes = axes.flatten()
    fig.suptitle(f"{PROTEIN_NAME} Angle Analysis", fontsize=30, fontweight='bold')

    # --- Plotting Loop ---
    for i, (ff_folder, config) in enumerate(FORCE_FIELD_CONFIG.items()):
        ax = axes[i]
        ff_name = config['name']
        ax.set_title(ff_name, fontsize=22, fontweight='bold')

        if ff_name not in all_results:
            ax.text(0.5, 0.5, 'No Data', ha='center', va='center', fontsize=16)
            continue

        all_takes_data = all_results[ff_name]
        for take, (times, angles) in all_takes_data.items():
            running_avg = running_average(angles, window_size_frames)
            current_times = times[:len(running_avg)]
            ax.plot(current_times, running_avg, linewidth=1.5, alpha=0.5)

    # --- Axis Synchronization and Formatting Loop ---
    min_x, max_x, min_y, max_y = np.inf, -np.inf, np.inf, -np.inf
    for ax in axes:
        if ax.has_data():
            l, r = ax.get_xlim()
            b, t = ax.get_ylim()
            min_x, max_x = min(min_x, l), max(max_x, r)
            min_y, max_y = min(min_y, b), max(max_y, t)

    for ax in axes:
        ax.grid(True, linestyle='--', alpha=0.7)
        if ax.has_data():
            ax.set_xlim(min_x, max_x)
            ax.set_ylim(min_y, max_y)

        # MODIFIED: Apply labels to every subplot
        ax.set_xlabel("Time (µs)", fontsize=20)
        ax.set_ylabel("Angle (°)", fontsize=20)
        ax.tick_params(axis='both', which='major', labelsize=16)

    plt.tight_layout(rect=[0, 0.03, 1, 0.95])
    output_filename = f"{PROTEIN_NAME}_Angle_Collage_Averaged.png"
    plt.savefig(output_filename)
    plt.close()
    print(f"\nCollage plot saved as {output_filename}")


def main():
    """Main execution function to drive the data processing and plotting."""
    all_results, time_per_frame_us = {}, None
    print(f"Starting {PROTEIN_NAME} angle analysis...")

    for ff_folder, config in FORCE_FIELD_CONFIG.items():
        ff_name = config['name']
        print(f"\n===== Processing Force Field: {ff_name} =====")

        base_path = os.path.join(BASE_DIR, ff_folder)
        yaml_search_path = os.path.join(base_path, "1_monomer") if ff_folder == "12_AA" else base_path
        if config.get('uses_temp_folder', False):
            yaml_search_path = os.path.join(yaml_search_path, TEMP_FOLDER)

        yaml_file_path = os.path.join(yaml_search_path, 'protein_names.yaml')
        chain_id = get_chain_id_from_yaml(yaml_file_path, PROTEIN_NAME)
        if not chain_id:
            print(f"    -> Could not determine chain ID. Skipping this force field.")
            continue
        print(f"  -> Found '{PROTEIN_NAME}' on Chain ID: '{chain_id}' from YAML file.")

        current_path = yaml_search_path
        atom_name = config['atom_name']
        resid_list = config['resids']

        ff_takes_data = {}
        for i in range(1, TAKE_COUNT + 1):
            take_path = os.path.join(current_path, f"Take_{i}")
            print(f"  -- Analyzing: {take_path} (resids: {resid_list}, atom: '{atom_name}')")
            if not os.path.isdir(take_path):
                print(f"    -> Warning: Directory not found - {take_path}")
                continue

            xtc_file = "md_noWater_PBC_unwrapped_1000FRAMES.xtc"
            pdb_file = "md_0_1Mu.pdb" if ff_name in ["SIRAH hybrid", "M3", "M2", "M2PW"] else "md_0_1002ns.pdb"

            pdb_path, xtc_path = os.path.join(take_path, pdb_file), os.path.join(take_path, xtc_file)
            if not (os.path.exists(pdb_path) and os.path.exists(xtc_path)):
                print(f"    -> Warning: Could not find '{pdb_file}' or '{xtc_file}' in {take_path}")
                continue

            result = process_simulation(pdb_path, xtc_path, chain_id, resid_list, atom_name)
            if result is not None:
                times, angles = result
                ff_takes_data[f"Take_{i}"] = (times, angles)
                if time_per_frame_us is None and len(times) > 1:
                    time_per_frame_us = times[1] - times[0]

        if ff_takes_data:
            all_results[ff_name] = ff_takes_data

    if not all_results:
        print("\nNo data processed. Cannot generate plot.")
        return

    if time_per_frame_us and time_per_frame_us > 0:
        window_size_frames = int(AVG_WINDOW_US / time_per_frame_us)
        print(f"\nCalculated running average window: {window_size_frames} frames for {AVG_WINDOW_US:.2f} µs.")
    else:
        print("\nCould not determine time per frame. Defaulting to window of 50 frames.")
        window_size_frames = 50

    plot_angle_collage(all_results, window_size_frames)


if __name__ == "__main__":
    main()