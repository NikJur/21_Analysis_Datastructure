import os
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda
from MDAnalysis.analysis import rms

"""
This script generates a 2x3 collage plot of RMSD data for RbsB protein
simulations across six different force fields using a hybrid approach.

Key Operations:
1.  For All-Atom (AA) force fields (AMBER, CHARMM, SIRAH), it calculates RMSD
    on-the-fly from simulation trajectories against a reference PDB.
2.  For Coarse-Grained (CG) force fields (M3, M2, M2PW), it reads
    pre-calculated RMSD data from '_rmsd.dat' files located within a
    'rmsd_results' subdirectory.
3.  A temperature-specific sub-directory ('3_303K') is added to the path
    ONLY for the Coarse-Grained force fields.
4.  All RMSD values are processed into nanometers (nm) and plotted against a
    time axis of 0 to 1.0 microseconds (us).
5.  The final output is a 2x3 collage plot showing the RMSD for each force field.
6.  The script also calculates and prints the overall average and standard
    deviation of RMSD values across all replicas for each force field.
"""

# --- Configuration ---
# NOTE: Please update paths and filenames as needed for your setup.
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/"
FORCE_FIELD_CONFIG = {
    # All-Atom Force Fields - will be calculated on the fly
    "20_AMBER": {
        "name": "AMBER", "uses_temp_folder": False, "source": "calculate",
        "pdb": "RbsB_backbone_reference.pdb",
        "xtc": "RbsB_backbone_fitted.xtc",
        "selection": "backbone"
    },
    "12_AA": {
        "name": "CHARMM", "uses_temp_folder": False, "source": "calculate",
        "pdb": "RbsB_backbone_reference.pdb",
        "xtc": "RbsB_backbone_fitted.xtc",
        "selection": "backbone"
    },
    "13_SIRAH": {
        "name": "SIRAH", "uses_temp_folder": False, "source": "calculate",
        "pdb": "RbsB_backbone_reference.pdb",
        "xtc": "RbsB_backbone_fitted.xtc",
        "selection": "backbone"
    },
    # Coarse-Grained Force Fields - will be read from .dat files
    "9_Martini3": {
        "name": "M3", "uses_temp_folder": True, "source": "read"
    },
    "10_Martini2_nonPW": {
        "name": "M2", "uses_temp_folder": True, "source": "read"
    },
    "11_Martini2_PW": {
        "name": "M2PW", "uses_temp_folder": True, "source": "read"
    }
}

# --- Simulation & Analysis Parameters ---
TAKE_COUNT = 5
TEMP_FOLDER = "3_303K"


def calculate_rmsd_on_the_fly(directory, config):
    """
    Calculates RMSD directly from trajectory files against a reference PDB.

    Args:
        directory (str): Path to the directory with simulation files.
        config (dict): Configuration for the specific force field.

    Returns:
        A tuple of (time_array_us, rmsd_array_nm) or (None, None).
    """
    try:
        pdb_path = os.path.join(directory, config['pdb'])
        xtc_path = os.path.join(directory, config['xtc'])
        selection_str = config['selection']
        print(f"    -> Calculating RMSD with selection: '{selection_str}'")

        ref = mda.Universe(pdb_path)
        u = mda.Universe(pdb_path, xtc_path)
        rmsd_analysis = rms.RMSD(u, ref, select=selection_str, groupselections=[selection_str])
        rmsd_analysis.run()

        results = rmsd_analysis.results.rmsd
        times_us = results[:, 1] / 1_000_000  # ps to µs
        rmsd_values_nm = results[:, 2] / 10.0  # Å to nm
        return times_us, rmsd_values_nm

    except Exception as e:
        print(f"  -> ERROR calculating RMSD in {directory}: {e}")
        return None, None


def read_rmsd_from_dat_file(directory):
    """
    Reads RMSD data from a pre-calculated '_rmsd.dat' file.

    Args:
        directory (str): Path to the 'rmsd_results' directory.

    Returns:
        A tuple of (time_array_us, rmsd_array_nm) or (None, None).
    """
    rmsd_filename = None
    try:
        if os.path.isdir(directory):
            for f in os.listdir(directory):
                if f.endswith('_rmsd.dat'):
                    rmsd_filename = f
                    break
        if not rmsd_filename:
            print(f"  -> WARNING: No '_rmsd.dat' file found in {directory}")
            return None, None

        file_path = os.path.join(directory, rmsd_filename)
        with open(file_path, 'r') as f:
            rmsd_values_A = [float(line.strip()) for line in f]

        if not rmsd_values_A:
            print(f"  -> WARNING: File is empty - {file_path}")
            return None, None

        rmsd_values_nm = np.array(rmsd_values_A) / 10.0
        times_us = np.linspace(0, 1.0, len(rmsd_values_nm))
        return times_us, rmsd_values_nm

    except Exception as e:
        print(f"  -> ERROR reading file in {directory}: {e}")
        return None, None


def plot_collage(all_results):
    """
    Generates and saves the 2x3 collage plot for the RMSD data.
    """
    fig, axes = plt.subplots(2, 3, figsize=(18, 8), sharey=False)
    axes = axes.flatten()
    plot_order = ["AMBER", "CHARMM", "SIRAH", "M3", "M2", "M2PW"]

    for ax, field_name in zip(axes, plot_order):
        ax.set_title(field_name, fontsize=20, weight='bold')
        if field_name not in all_results:
            ax.axis('off')
            continue

        all_takes_data = all_results[field_name]
        for take, (times, rmsds_nm) in all_takes_data.items():
            ax.plot(times, rmsds_nm, linewidth=0.8, alpha=1.0)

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

    plt.tight_layout(pad=2.0, w_pad=1.5, h_pad=2.5)
    output_filename = "RbsB_RMSD_Collage_Hybrid.png"
    plt.savefig(output_filename, dpi=600, bbox_inches='tight')
    plt.show()
    plt.close()
    print(f"\nCollage plot saved as {output_filename}")


def main():
    """
    Main function to drive the RMSD data processing and plotting.
    """
    all_results = {}
    print("Starting hybrid RMSD analysis...")

    for ff_folder, config in FORCE_FIELD_CONFIG.items():
        ff_name = config['name']
        print(f"\nProcessing Force Field: {ff_name} (Source: {config['source']})")

        base_path = os.path.join(BASE_DIR, ff_folder)
        if ff_folder == "12_AA":
            base_path = os.path.join(base_path, "1_monomer")
        if config.get('uses_temp_folder', False):
            base_path = os.path.join(base_path, TEMP_FOLDER)

        ff_takes_data = {}
        for i in range(1, TAKE_COUNT + 1):
            take_folder_name = f"Take_{i}"
            take_path = os.path.join(base_path, take_folder_name)
            print(f"  Analyzing in: {take_path}")

            times, rmsds_nm = None, None
            if config['source'] == 'calculate':
                if os.path.isdir(take_path):
                    times, rmsds_nm = calculate_rmsd_on_the_fly(take_path, config)
                else:
                    print(f"  -> WARNING: Directory not found - {take_path}")
            elif config['source'] == 'read':
                rmsd_dir_path = os.path.join(take_path, "rmsd_results")
                times, rmsds_nm = read_rmsd_from_dat_file(rmsd_dir_path)

            if rmsds_nm is not None:
                ff_takes_data[take_folder_name] = (times, rmsds_nm)

        # <<< START: New section for calculating and printing average/SD >>>
        # This block aggregates all RMSD data points from all successful
        # replicas (takes) for the current force field to compute statistics.
        if ff_takes_data:
            # Concatenate RMSD values from all replicas into a single array
            all_replicas_rmsds = np.concatenate([data[1] for data in ff_takes_data.values()])

            # Calculate the mean and standard deviation
            mean_rmsd = np.mean(all_replicas_rmsds)
            std_rmsd = np.std(all_replicas_rmsds)

            # Print the formatted results for the current force field
            print(f"  -> Overall Average RMSD for {ff_name}: {mean_rmsd:.4f} ± {std_rmsd:.4f} nm")

            all_results[ff_name] = ff_takes_data
        # <<< END: New section >>>

    if not all_results:
        print("\nNo data was processed. Cannot generate plot.")
        return

    plot_collage(all_results)


if __name__ == "__main__":
    main()