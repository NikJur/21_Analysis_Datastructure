#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Computes the longest residency time of individual water molecules
within a protein binding site from GROMACS trajectories for multiple
simulation runs ("Takes") and generates a collage of the results.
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


def analyze_water_residency(topology_file, trajectory_file, stride=100, take_name=""):
    """
    Analyzes water residency time in a protein binding site.

    Args:
        topology_file (str): Path to the topology file (e.g., .gro, .pdb).
        trajectory_file (str): Path to the trajectory file (e.g., .xtc, .dcd).
        stride (int): Analyze every Nth frame of the trajectory.
        take_name (str): The name of the current run (e.g., "Take_1") for output naming.

    Returns:
        pd.DataFrame: A DataFrame containing the residency time results, or None on failure.
    """
    print(f"\n{'=' * 50}")
    print(f"Analyzing Water Residency Times for {take_name}")
    print(f"{'=' * 50}")

    # --- Load Universe ---
    print("Loading trajectory...")
    try:
        u = mda.Universe(topology_file, trajectory_file)
    except Exception as e:
        print(f"Error loading files for {take_name}: {e}")
        return None

    print(f"Trajectory contains {len(u.trajectory)} frames.")

    # --- Atom Selections (More Robust) ---
    LIGAND_SELECTION = "resname 0RB or resname ROH or resname BRIBP"
    PROTEIN_SELECTION = "protein"
    WATER_SELECTION = "water or resname OPC or resname SOL"

    # --- Define Binding Site ---
    ligand = u.select_atoms(LIGAND_SELECTION)
    if len(ligand) == 0:
        print(f"Error in {take_name}: No atoms found for ligand selection '{LIGAND_SELECTION}'. Skipping.")
        return None

    print(f"Found {ligand.n_atoms} ligand atoms.")

    BINDING_SITE_DEFINITION_CUTOFF = 4.0  # Angstroms
    u.trajectory[0]  # Set universe to the first frame
    binding_site_atoms = u.select_atoms(
        f"({PROTEIN_SELECTION}) and around {BINDING_SITE_DEFINITION_CUTOFF} ({LIGAND_SELECTION})")

    if binding_site_atoms.n_atoms == 0:
        print(
            f"Warning in {take_name}: No protein atoms found within {BINDING_SITE_DEFINITION_CUTOFF} Å of the ligand.")
        print("Consider increasing BINDING_SITE_DEFINITION_CUTOFF or checking selections. Skipping.")
        return None
    print(f"Binding site defined with {binding_site_atoms.n_atoms} atoms.")

    # --- Identify All Water Molecules ---
    all_waters = u.select_atoms(WATER_SELECTION)
    if not all_waters:
        print(f"Error in {take_name}: No water molecules found using the selection '{WATER_SELECTION}'. Skipping.")
        return None

    water_resids = np.unique(all_waters.resids)
    print(f"Found {len(water_resids)} unique water molecules in the system to track.")

    # --- Track Water Presence Over Time ---
    presence_dict = {resid: [] for resid in water_resids}
    RESIDENCY_CUTOFF = 3.5  # Angstroms

    print(f"Tracking water presence within {RESIDENCY_CUTOFF} Å of the binding site atoms...")
    print(f"Analyzing every {stride} frames...")

    for ts in tqdm(u.trajectory[:6500:stride], desc=f"Processing {take_name}"):
        waters_in_site = u.select_atoms(
            f"byres ({WATER_SELECTION} and around {RESIDENCY_CUTOFF} group binding_site)",
            binding_site=binding_site_atoms
        )
        current_resids_in_site = set(waters_in_site.resids)

        for resid in water_resids:
            presence_dict[resid].append(1 if resid in current_resids_in_site else 0)

    # --- Compute Maximum Residency Times ---
    results = []
    time_per_step_ps = u.trajectory.dt * stride
    print(f"\nCalculation for {take_name} based on an effective time step of {time_per_step_ps:.2f} ps.")

    for resid, presence in presence_dict.items():
        if not any(presence):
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
        print(f"No water molecules were observed within the binding site for {take_name}.")
        return None

    df = pd.DataFrame(results)
    df = df.sort_values("Max_Residency_Time_ns", ascending=False)

    # --- Save Individual Results ---
    output_csv = f"water_residency_times_{take_name}.csv"
    df.to_csv(output_csv, index=False)
    print(f"\nTop 5 longest residency times for {take_name}:")
    print(df.head())
    print(f"\nFull residency times for {take_name} saved to: {output_csv}")

    return df


if __name__ == "__main__":
    # --- IMPORTANT: Set your base directory here ---
    base_folder_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_SIRAH/"
    num_takes = 7
    all_results = {}

    # --- Loop Through Takes and Run Analysis ---
    for i in range(1, num_takes + 1):
        take_name = f"Take_{i}"
        folder_dir = os.path.join(base_folder_dir, take_name)

        # --- Define file paths for the current take ---
        topology_file_path = os.path.join(folder_dir, "md_0_1002ns.gro")
        xtc_file_path = os.path.join(folder_dir, "md_2_1002ns.xtc")

        # --- Check if files exist before running ---
        if not os.path.exists(topology_file_path):
            print(f"\n--- Skipping {take_name}: Topology file not found at {topology_file_path} ---")
            continue
        if not os.path.exists(xtc_file_path):
            print(f"\n--- Skipping {take_name}: Trajectory file not found at {xtc_file_path} ---")
            continue

        # --- Run the analysis and store the resulting DataFrame ---
        residency_df = analyze_water_residency(topology_file_path, xtc_file_path, stride=100, take_name=take_name)
        if residency_df is not None and not residency_df.empty:
            all_results[take_name] = residency_df

    # --- Plotting The Collage ---
    if not all_results:
        print("\nNo results were generated. Cannot create a plot.")
    else:
        # Determine grid size (3x3 grid for up to 9 plots)
        nrows, ncols = 3, 3
        fig, axes = plt.subplots(nrows, ncols, figsize=(18, 15), sharex=True, sharey=True)
        axes = axes.flatten()  # Flatten for easy 1D indexing

        print(f"\n{'=' * 60}")
        print("Generating plot collage...")
        print(f"{'=' * 60}")

        for i, take_name in enumerate(sorted(all_results.keys())):
            df = all_results[take_name]
            ax = axes[i]

            # ‼️ CORRECTED LINE HERE ‼️
            # Convert pandas Series to a clean NumPy array to avoid type errors
            residency_times_us = df["Max_Residency_Time_us"].to_numpy()
            ax.hist(residency_times_us, bins=50, color='dodgerblue', edgecolor='black')

            ax.set_title(take_name.replace("_", " "), fontsize=22)
            ax.grid(True, linestyle='--', alpha=0.6)

            # --- Set custom axis limits and ticks from original script ---
            ax.set_xlim(left=0, right=0.5)
            ax.set_ylim(top=10)
            ax.tick_params(axis='both', which='major', labelsize=18)

        # --- Finalize Collage ---
        # Turn off any unused subplots
        for j in range(len(all_results), nrows * ncols):
            axes[j].set_visible(False)

        # Add shared labels for the entire figure
        fig.supxlabel("Max. Cont. Residency Time (µs)", fontsize=26, y=0.02)
        fig.supylabel("Number of Water Molecules", fontsize=26, x=0.04)
        fig.suptitle("Distribution of Water Residency Times in Binding Site", fontsize=30, y=0.98)

        plt.tight_layout(rect=[0.05, 0.05, 1, 0.95])  # Adjust layout

        output_plot_collage = "water_residency_histogram_collage.png"
        plt.savefig(output_plot_collage, dpi=600)
        print(f"\nPlot collage saved to: {output_plot_collage}")
        plt.show()