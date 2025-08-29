import os
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda
from MDAnalysis.analysis import rms
import yaml

"""
This script generates a 2x3 collage plot of RMSD data for a specific protein
simulations across six different force fields using a hybrid approach.
"""

# --- Configuration ---
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/"
PROTEIN_NAME = "FkpA"  # Define the protein you want to analyze

FORCE_FIELD_CONFIG = {
    # All-Atom Force Fields
    "20_AMBER": {
        "name": "AMBER", "uses_temp_folder": False, "source": "calculate",
        "pdb": f"{PROTEIN_NAME}_backbone_reference.pdb",
        "xtc": f"{PROTEIN_NAME}_backbone_fitted.xtc",
        "selection": "backbone"
    },
    "12_AA": {
        "name": "CHARMM", "uses_temp_folder": False, "source": "calculate",
        "pdb": f"{PROTEIN_NAME}_backbone_reference.pdb",
        "xtc": f"{PROTEIN_NAME}_backbone_fitted.xtc",
        "selection": "backbone"
    },
    "13_SIRAH": {
        "name": "SIRAH hybrid", "uses_temp_folder": False, "source": "calculate",
        "pdb": f"{PROTEIN_NAME}_backbone_reference.pdb",
        "xtc": f"{PROTEIN_NAME}_backbone_fitted.xtc",
        "selection": "backbone"
    },
    # Coarse-Grained Force Fields
    "9_Martini3": {"name": "M3", "uses_temp_folder": True, "source": "read"},
    "10_Martini2_nonPW": {"name": "M2", "uses_temp_folder": True, "source": "read"},
    "11_Martini2_PW": {"name": "M2PW", "uses_temp_folder": True, "source": "read"}
}

# --- Simulation & Analysis Parameters ---
TAKE_COUNT = 5
TEMP_FOLDER = "3_303K"


def get_chain_label_from_yaml(yaml_path, protein_name):
    """
    Reads a YAML file to find the chain label for a given protein name.

    Args:
        yaml_path (str): The full path to the protein_names.yaml file.
        protein_name (str): The name of the protein to look for (e.g., 'FkpA').

    Returns:
        str: The corresponding chain label (e.g., 'D') or None if not found.
    """
    try:
        with open(yaml_path, 'r') as f:
            data = yaml.safe_load(f)

        chain_map = data.get('chain_labels', {})
        for chain, name in chain_map.items():
            if name == protein_name:
                return chain  # Return the label if the protein name matches

        print(f"  -> WARNING: Protein '{protein_name}' not found in {yaml_path}")
        return None
    except FileNotFoundError:
        print(f"  -> ERROR: YAML file not found at {yaml_path}")
        return None
    except Exception as e:
        print(f"  -> ERROR: Failed to read or parse YAML file {yaml_path}: {e}")
        return None


def calculate_rmsd_on_the_fly(directory, config):
    try:
        pdb_path = os.path.join(directory, config['pdb'])
        xtc_path = os.path.join(directory, config['xtc'])
        selection_str = config['selection']
        print(f"     -> Calculating RMSD with selection: '{selection_str}'")

        ref = mda.Universe(pdb_path)
        u = mda.Universe(pdb_path, xtc_path)
        rmsd_analysis = rms.RMSD(u, ref, select=selection_str, groupselections=[selection_str])
        rmsd_analysis.run()

        results = rmsd_analysis.results.rmsd
        times_us = results[:, 1] / 1_000_000
        rmsd_values_nm = results[:, 2] / 10.0
        return times_us, rmsd_values_nm

    except Exception as e:
        print(f"  -> ERROR calculating RMSD in {directory}: {e}")
        return None, None


def read_rmsd_from_dat_file(directory, chain_label):
    try:
        expected_filename = f"{chain_label}_rmsd.dat"
        file_path = os.path.join(directory, expected_filename)

        if not os.path.isfile(file_path):
            print(f"  -> WARNING: Expected file not found: {file_path}")
            return None, None

        with open(file_path, 'r') as f:
            rmsd_values_A = [float(line.strip()) for line in f]

        if not rmsd_values_A:
            print(f"  -> WARNING: File is empty - {file_path}")
            return None, None

        rmsd_values_nm = np.array(rmsd_values_A) / 10.0
        times_us = np.linspace(0, 1.0, len(rmsd_values_nm))
        return times_us, rmsd_values_nm

    except Exception as e:
        print(f"  -> ERROR reading file {expected_filename} in {directory}: {e}")
        return None, None


def plot_collage(all_results):
    """
    Generates and saves a 2x3 collage of RMSD plots for different force fields.

    This function now also calculates and plots the average RMSD trajectory for each
    force field as a dashed black line. Individual replica trajectories are plotted
    with increased transparency to emphasize the average trend.

    Args:
        all_results (dict): A dictionary containing the RMSD data.
                            Keys are force field names, and values are dictionaries
                            of replica data (times and RMSD arrays).
    """
    fig, axes = plt.subplots(2, 3, figsize=(18, 8), sharey=False)
    axes = axes.flatten()
    plot_order = ["AMBER", "CHARMM", "SIRAH hybrid", "M3", "M2", "M2PW"]

    for ax, field_name in zip(axes, plot_order):
        ax.set_title(field_name, fontsize=20, weight='bold')
        if field_name not in all_results:
            ax.axis('off')
            continue

        all_takes_data = all_results[field_name]

        # --- MODIFICATION 1: Prepare data and plot replicas with transparency ---
        # Store all replica data to be used for averaging
        replica_times_list = [data[0] for data in all_takes_data.values()]
        replica_rmsds_list = [data[1] for data in all_takes_data.values()]

        # Plot each individual replica with a lower alpha for transparency
        for times, rmsds_nm in zip(replica_times_list, replica_rmsds_list):
            ax.plot(times, rmsds_nm, linewidth=0.8, alpha=0.4) # Alpha reduced from 1.0

        # --- MODIFICATION 2: Calculate and plot the average line ---
        if replica_times_list and replica_rmsds_list:
            # Create a common time axis for averaging. This is crucial if replicas
            # have different numbers of frames or time steps.
            # We find the longest simulation to define the new axis range and resolution.
            max_duration = max(t[-1] for t in replica_times_list if len(t) > 0)
            max_points = max(len(t) for t in replica_times_list)
            common_time_axis = np.linspace(0, max_duration, num=max_points)

            # Interpolate each replica's RMSD data onto the common time axis
            interpolated_rmsds = []
            for times, rmsds in zip(replica_times_list, replica_rmsds_list):
                if len(times) > 1: # np.interp requires at least 2 data points
                    interp_values = np.interp(common_time_axis, times, rmsds)
                    interpolated_rmsds.append(interp_values)

            # Calculate the mean across all interpolated replicas
            if interpolated_rmsds:
                mean_rmsd_curve = np.mean(np.array(interpolated_rmsds), axis=0)
                # Plot the average curve as a dashed black line
                ax.plot(common_time_axis, mean_rmsd_curve, color='black', linestyle='--', linewidth=1.5)

        # --- End of Modifications ---

        ax.set_ylim(0, 3.0)
        ax.set_xlim(-0.04, 1.04)
        ax.set_xticks(np.arange(0, 1.1, 0.2))
        ax.set_xlabel("Time (µs)", fontsize=18)
        ax.set_ylabel("RMSD (nm)", fontsize=18)
        ax.tick_params(axis='both', which='major', labelsize=14)
        ax.grid(True, linestyle='--', alpha=0.6)
        ax.set_box_aspect(1 / 1.5)

    plt.tight_layout(pad=2.0, w_pad=1.5, h_pad=2.5)
    output_filename = f"{PROTEIN_NAME}_RMSD_Collage_Hybrid_Avg.png" # Updated filename
    plt.savefig(output_filename, dpi=600, bbox_inches='tight')
    plt.show()
    plt.close()
    print(f"\nCollage plot saved as {output_filename}")


def main():
    """
    Main function to drive the RMSD data processing and plotting.
    """
    all_results = {}
    print(f"Starting hybrid RMSD analysis for {PROTEIN_NAME}...")

    for ff_folder, config in FORCE_FIELD_CONFIG.items():
        ff_name = config['name']
        print(f"\nProcessing Force Field: {ff_name} (Source: {config['source']})")

        base_path = os.path.join(BASE_DIR, ff_folder)
        if ff_folder == "12_AA":
            base_path = os.path.join(base_path, "1_monomer")
        if config.get('uses_temp_folder', False):
            base_path = os.path.join(base_path, TEMP_FOLDER)

        chain_label_for_ff = None
        if config['source'] == 'read':
            yaml_file_path = os.path.join(base_path, 'protein_names.yaml')
            chain_label_for_ff = get_chain_label_from_yaml(yaml_file_path, PROTEIN_NAME)

            if not chain_label_for_ff:
                print(f"  -> SKIPPING Force Field {ff_name} (could not find chain label).")
                continue

            print(f"  -> Found chain label '{chain_label_for_ff}' for {PROTEIN_NAME} in this directory.")

        ff_takes_data = {}
        for i in range(1, TAKE_COUNT + 1):
            take_folder_name = f"Take_{i}"
            take_path = os.path.join(base_path, take_folder_name)
            print(f"   Analyzing in: {take_path}")

            times, rmsds_nm = None, None
            if config['source'] == 'calculate':
                if os.path.isdir(take_path):
                    times, rmsds_nm = calculate_rmsd_on_the_fly(take_path, config)
                else:
                    print(f"  -> WARNING: Directory not found - {take_path}")
            elif config['source'] == 'read':
                rmsd_dir_path = os.path.join(take_path, "rmsd_results")
                times, rmsds_nm = read_rmsd_from_dat_file(rmsd_dir_path, chain_label_for_ff)

            if rmsds_nm is not None:
                ff_takes_data[take_folder_name] = (times, rmsds_nm)

        if ff_takes_data:
            rmsds_after_equilibration = [
                rmsds[times > 0.2] for times, rmsds in ff_takes_data.values()
            ]

            if any(arr.size > 0 for arr in rmsds_after_equilibration):
                all_replicas_rmsds = np.concatenate(rmsds_after_equilibration)
                mean_rmsd = np.mean(all_replicas_rmsds)
                std_rmsd = np.std(all_replicas_rmsds)
                print(f"  -> Overall Average RMSD for {ff_name} (from 0.2 µs): {mean_rmsd:.4f} ± {std_rmsd:.4f} nm")
            else:
                print(f"  -> WARNING: No data available for {ff_name} after 0.2 µs to calculate average.")

            all_results[ff_name] = ff_takes_data

    if not all_results:
        print("\nNo data was processed. Cannot generate plot.")
        return

    plot_collage(all_results)


if __name__ == "__main__":
    main()