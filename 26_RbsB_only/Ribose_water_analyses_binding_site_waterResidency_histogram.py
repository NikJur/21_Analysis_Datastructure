#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Computes the longest residency time of individual water molecules
within a protein binding site from a GROMACS trajectory.
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from tqdm import tqdm
import MDAnalysis as mda
from itertools import groupby
import warnings

# Suppress a common but harmless warning from MDAnalysis
warnings.filterwarnings('ignore', category=UserWarning, module='MDAnalysis')


def get_continuous_blocks(presence_array):
    """Get lengths of continuous blocks of 1s in a binary array."""
    return [sum(1 for _ in group) for key, group in groupby(presence_array) if key == 1]


def analyze_water_residency(topology_file, trajectory_file, stride=100):
    """
    Analyzes water residency time in a protein binding site.

    Args:
        topology_file (str): Path to the topology file (e.g., .gro, .pdb).
        trajectory_file (str): Path to the trajectory file (e.g., .xtc, .dcd).
        stride (int): Analyze every Nth frame of the trajectory.
    """
    print(f"\n{'=' * 50}")
    print(f"Analyzing Water Residency Times")
    print(f"{'=' * 50}")

    # --- Load Universe ---
    print("Loading trajectory...")
    try:
        u = mda.Universe(topology_file, trajectory_file)
    except Exception as e:
        print(f"Error loading files: {e}")
        return

    print(f"Trajectory contains {len(u.trajectory)} frames.")

    # --- Atom Selections (More Robust) ---
    LIGAND_SELECTION = "resname 0RB or resname ROH or resname BRIBP"
    PROTEIN_SELECTION = "protein"
    # Use MDAnalysis's 'water' keyword for robust selection across different water models (SOL, WAT, HOH, etc.)
    WATER_SELECTION = "water or resname OPC or resname SOL"

    # --- Define Binding Site ---
    # It's crucial to check if the ligand is found first.
    ligand = u.select_atoms(LIGAND_SELECTION)
    if len(ligand) == 0:
        print(f"Error: No atoms found for ligand selection '{LIGAND_SELECTION}'. Exiting.")
        return
    print(f"Found {ligand.n_atoms} ligand atoms.")

    # Define the binding site as protein atoms near the ligand in the first frame.
    # This creates a static reference volume for the analysis.
    BINDING_SITE_DEFINITION_CUTOFF = 4.0  # Angstroms
    u.trajectory[0]  # Set universe to the first frame
    binding_site_atoms = u.select_atoms(
        f"({PROTEIN_SELECTION}) and around {BINDING_SITE_DEFINITION_CUTOFF} ({LIGAND_SELECTION})")

    if binding_site_atoms.n_atoms == 0:
        print(f"Warning: No protein atoms found within {BINDING_SITE_DEFINITION_CUTOFF} Å of the ligand.")
        print("Consider increasing BINDING_SITE_DEFINITION_CUTOFF or checking your selections. Exiting.")
        return
    print(f"Binding site defined with {binding_site_atoms.n_atoms} atoms.")

    # --- VMD Selection Output (for visual check) ---
    # vmd_indices = binding_site_atoms.indices
    # index_str = ' '.join(map(str, vmd_indices))
    # print("\n--- For VMD Visualization ---")
    # print("Copy-paste this into the VMD Tk Console to see the binding site:")
    # print(f'set sel [atomselect top "index {index_str}"]\n')

    # --- Identify All Water Molecules in the System ---
    all_waters = u.select_atoms(WATER_SELECTION)
    if not all_waters:
        print("Error: No water molecules found using the selection 'water'. Check your topology file.")
        return

    water_resids = np.unique(all_waters.resids)
    print(f"Found {len(water_resids)} unique water molecules in the system to track.")

    # --- Track Water Presence Over Time ---
    presence_dict = {resid: [] for resid in water_resids}
    RESIDENCY_CUTOFF = 3.5  # Angstroms. A water is "in the site" if it's this close.

    print(f"Tracking water presence within {RESIDENCY_CUTOFF} Å of the binding site atoms...")
    print(f"Analyzing every {stride} frames...")

    for ts in tqdm(u.trajectory[:6500:stride]):    #6500 for SIRAH2 #7600 for AMBER7  #4100 for CHARMM1
    # for ts in tqdm(u.trajectory[::stride]):

        # Select whole water residues where any atom is within the cutoff distance
        waters_in_site = u.select_atoms(
            f"byres ({WATER_SELECTION} and around {RESIDENCY_CUTOFF} group binding_site)",
            binding_site=binding_site_atoms
        )
        # The coordinates of the LIGAND_SELECTION are updated automatically for each timestep.
        # waters_in_site = u.select_atoms(
        #     f"byres ({WATER_SELECTION} and around {RESIDENCY_CUTOFF} ({LIGAND_SELECTION}))"
        # )
        current_resids_in_site = set(waters_in_site.resids)

        for resid in water_resids:
            presence_dict[resid].append(1 if resid in current_resids_in_site else 0)

    # --- Compute Maximum Residency Times ---
    results = []
    # IMPORTANT: The effective time step is the trajectory dt multiplied by the stride
    time_per_step_ps = u.trajectory.dt * stride

    print(f"\nCalculation based on an effective time step of {time_per_step_ps:.2f} ps.")

    for resid, presence in presence_dict.items():
        if not any(presence):  # Skip waters that never entered the site
            continue

        continuous_blocks = get_continuous_blocks(presence)
        if continuous_blocks:
            max_block = max(continuous_blocks)
            max_time_ps = max_block * time_per_step_ps
            results.append({
                "Resid": resid,
                "Max_Contiguous_Frames": max_block,
                "Max_Residency_Time_ps": max_time_ps,
                "Max_Residency_Time_ns": max_time_ps / 1000.0,
                "Max_Residency_Time_us": max_time_ps / 1000000.0
            })

    if not results:
        print("No water molecules were observed within the binding site during the simulation.")
        return

    df = pd.DataFrame(results)
    df = df.sort_values("Max_Residency_Time_ns", ascending=False)

    # --- Save Results ---
    output_csv = "water_residency_times.csv"
    df.to_csv(output_csv, index=False)
    print(f"\nTop 5 longest residency times:")
    print(df.head())
    print(f"\nFull residency times saved to: {output_csv}")

    # --- Plotting ---
    plt.figure(figsize=(6, 6))
    plt.hist(df["Max_Residency_Time_us"], bins=50, color='dodgerblue', edgecolor='black')
    plt.xlabel("Max. Cont. Residency Time (µs)", fontsize=22)
    plt.ylabel("Number of Water Molecules", fontsize=22)
    # plt.title("Distribution of Water Residency Times in Binding Site")

    # --- et custom axis limits ---
    plt.xlim(left=0, right=0.5)  # Set x-axis limit to 760 ns (0.76 µs)
    plt.ylim(top=10)  # Set y-axis limit to 10
    plt.tick_params(axis='both', which='major', labelsize=22) # Set tick label size


    plt.grid(True, linestyle='--', alpha=0.6)
    plt.tight_layout()
    output_plot = "water_residency_histogram.png"
    plt.savefig(output_plot, dpi=600)
    print(f"Plot saved to: {output_plot}")
    plt.show()


if __name__ == "__main__":
    # --- IMPORTANT: Set your file paths here ---
    try:
        folder_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_SIRAH/Take_2/"
        topology_file_path = os.path.join(folder_dir, "md_0_1002ns.gro")
        xtc_file_path = os.path.join(folder_dir, "md_2_1002ns.xtc")

        # Check if files exist before running
        if not os.path.exists(topology_file_path):
            print(f"Error: Topology file not found at {topology_file_path}")
        elif not os.path.exists(xtc_file_path):
            print(f"Error: Trajectory file not found at {xtc_file_path}")
        else:
            analyze_water_residency(topology_file_path, xtc_file_path, stride=100)

    except NameError:
        print(
            "\n--- Please update the folder_dir, topology_file_path, and xtc_file_path in the `if __name__ == '__main__':` block. ---")

