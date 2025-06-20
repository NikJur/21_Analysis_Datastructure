#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Analyzes the Role of Water in Protein-Ligand Unbinding from a GROMACS Trajectory.

This script uses MDAnalysis to calculate and correlate several key metrics that
describe the influence of water on a ligand's dissociation from a protein
binding pocket.

This version calculates and plots:
1.  Protein-Ligand center-of-mass (COM) distance.
2.  Number of water molecules within a shell of the binding site.

This version uses a .tpr file for topology and centers the trajectory on the
ENTIRE PROTEIN-LIGAND COMPLEX to ensure both remain whole and centered.
It also saves a subsampled (every 100th frame) transformed trajectory to
"MD_centered.xtc" for manual inspection.

The script outputs:
-   A new, subsampled trajectory file ('MD_centered.xtc') with the complex centered.
-   A CSV file ('analysis_data.csv') with the raw data for each frame.
-   A plot ('distance_plot.png') showing the COM distance over time.
-   A plot ('analysis_plot.png') visualizing the COM distance and water count over time.
"""
import argparse
import os
import MDAnalysis as mda
# --- CORRECTED IMPORT ---
# In modern versions of MDAnalysis (>=2.0), HydrogenBondAnalysis is in its own module.
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis

# --- VERSION-COMPATIBLE TRANSFORMS IMPORT ---
# This handles the ImportError for older MDAnalysis versions (< 2.0)
try:
    from MDAnalysis.analysis import transforms
except ImportError:
    # If the new path fails, import the functions from the old location
    from MDAnalysis.transformations import wrap, unwrap, center_in_box

    # Create a simple container to mimic the new 'transforms' module structure if needed
    class_transforms = None
else:
    class_transforms = transforms

from MDAnalysis.analysis.distances import distance_array
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from tqdm import tqdm
import warnings

# Suppress warnings from MDAnalysis for a cleaner output
warnings.filterwarnings('ignore', category=UserWarning, module='MDAnalysis')
warnings.filterwarnings('ignore', category=DeprecationWarning)


def analyze_unbinding(topology_file, trajectory_file):
    """
    Main analysis function for a single ligand.

    Args:
        topology_file (str): Path to the TPR file for topology.
        trajectory_file (str): Path to the XTC or TRR file for the trajectory.
    """
    print(f"\n{'=' * 50}")
    print(f"Starting analysis")
    print(f"{'=' * 50}")

    print(f"Loading universe from {topology_file} and {trajectory_file}...")
    try:
        # Load the trajectory without loading it all into memory
        u = mda.Universe(topology_file, trajectory_file, in_memory=False)
    except Exception as e:
        print(f"Error loading files: {e}")
        return

    # --- Define Atom Selections (Customize these if needed) ---
    LIGAND_SELECTION = "resname 0RB or resname ROH or resname BRIBP"
    PROTEIN_SELECTION = "protein"
    WATER_SELECTION = "resname OPC or resname SOL"
    # --- NEW: Define the whole complex for PBC correction ---
    COMPLEX_SELECTION = f"({PROTEIN_SELECTION}) or ({LIGAND_SELECTION})"

    # --- PBC TRANSFORMATION WORKFLOW ---
    # We now center on the ENTIRE COMPLEX to ensure it is always whole.
    print("Selecting protein-ligand complex as the reference for PBC wrapping and centering...")
    complex_group = u.select_atoms(COMPLEX_SELECTION)
    if complex_group.n_atoms == 0:
        print(f"Error: No atoms found for complex selection '{COMPLEX_SELECTION}'. Aborting.")
        return

    print("Setting up on-the-fly PBC transformations to center on the complex...")
    if class_transforms:  # For new MDAnalysis versions (>= 2.0)
        workflow = [
            class_transforms.unwrap(complex_group),
            class_transforms.center_in_box(complex_group, center='geometry'),
            class_transforms.wrap(u.atoms, compound='residues')
        ]
    else:  # For old MDAnalysis versions (< 2.0)
        workflow = [
            unwrap(complex_group),
            center_in_box(complex_group, center='geometry'),
            wrap(u.atoms, compound='residues')
        ]
    u.trajectory.add_transformations(*workflow)
    print("PBC transformations applied successfully.")
    # --- END OF PBC WORKFLOW ---

    # --- SAVE TRANSFORMED TRAJECTORY (FOR VISUAL DEBUGGING) ---
    output_xtc_path = os.path.join(os.path.dirname(trajectory_file), "MD_centered.xtc")
    print(f"\nWriting complex-centered trajectory to {output_xtc_path} (every 100th frame)...")
    # This loop iterates through every 100th frame of the trajectory, applies the transformations,
    # and writes the result to a new XTC file to speed up the process.
    with mda.Writer(output_xtc_path, n_atoms=u.atoms.n_atoms) as W:
        for ts in tqdm(u.trajectory[::100], desc="Writing frames"):
            W.write(u.atoms)
    print("Centered trajectory written successfully.")
    # --- END OF SAVING ---

    # --- START ANALYSIS ---
    # Define the binding site as protein residues within 3 Angstroms
    # of the ligand in the *first frame*.
    try:
        # Go to the first frame to define the binding site (trajectory was left at the end by the writer)
        u.trajectory[0]
        # Define the individual groups needed for the actual analysis
        ligand_group = u.select_atoms(LIGAND_SELECTION)
        protein_group = u.select_atoms(PROTEIN_SELECTION)

        if ligand_group.n_atoms == 0:
            print(f"Warning: No atoms found for selection '{LIGAND_SELECTION}'. Skipping.")
            return

        # Define binding site based on the ligand's position in the first frame. This selection is static.
        binding_site_selection = f"({PROTEIN_SELECTION}) and around 3 group ligand_ref"
        binding_site_group = u.select_atoms(binding_site_selection, ligand_ref=ligand_group)

        if binding_site_group.n_atoms == 0:
            raise ValueError("Selection for binding site resulted in 0 atoms.")
        else:
            print(f"\nNumber of Atoms in binding site = {binding_site_group.n_atoms}")

    except ValueError as e:
        print(f"\n--- ERROR ---")
        print(f"Error with selections: {e}")
        print("Please check your input files.")
        print("---------------")
        return

    print(f"Successfully selected {ligand_group.n_atoms} atom(s) for the ligand group.")
    print(f"Defined binding site with {binding_site_group.n_residues} residues.")

    # --- Initialize data storage ---
    results = []

    print(f"\nAnalyzing trajectory...")
    # --- Iterate through the trajectory ---
    # The transformations are applied automatically to each frame `ts` here.
    # By slicing the trajectory with [::100], we analyze every 100th frame.
    for ts in tqdm(u.trajectory[::100], desc="Analyzing frames"):
        # 1. Calculate Protein-Ligand COM Distance
        # This calculation is now free of PBC artifacts.
        ligand_com = ligand_group.center_of_mass()
        bindingsite_com = binding_site_group.center_of_mass()
        distance = np.linalg.norm(ligand_com - bindingsite_com)

        # 2. Count Water Molecules in the Binding Site "Shell"
        # The selection is dynamic and benefits from the wrapped coordinates.
        shell_selection = f"({WATER_SELECTION}) and around 2 group binding_site"
        water_in_shell = u.select_atoms(
            shell_selection,
            updating=True,  # Use updating selection for efficiency
            binding_site=binding_site_group
        ).n_residues

        results.append({
            "Time (ps)": ts.time,
            "Distance (A)": distance,
            "Water Count": water_in_shell
        })

    print("Analysis complete.")

    # --- Process and Save Data ---
    df = pd.DataFrame(results)
    output_csv = "analysis_data.csv"
    df.to_csv(output_csv, index=False)
    print(f"Data saved to {output_csv}")

    # --- Plotting ---
    print(f"Generating plots...")
    # Convert time from picoseconds to nanoseconds and microseconds
    time_ns = df["Time (ps)"] / 1000.0
    time_us = df["Time (ps)"] / 1000000.0

    # Convert distance from Angstroms to nanometers for the square plot
    distance_nm = df["Distance (A)"] / 10.0

    # --- NEW PLOT: Square plot of Ligand-Site COM Distance ---
    plt.figure(figsize=(6, 4))
    plt.plot(time_us, distance_nm, color='C0', lw=2)
    plt.xlabel("Time (µs)", fontsize=16)
    plt.ylabel("Δ (Ribose - Binding Site) (nm)", fontsize=16)
    plt.ylim(0, 13)
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.tight_layout()
    plt.tick_params(axis='both', labelsize=16) # Set tick label size

    new_plot_output = "distance_plot.png"
    plt.savefig(new_plot_output, dpi=600)
    print(f"Square distance plot saved to {new_plot_output}")
    plt.show()

    # --- ORIGINAL PLOT: 2x1 subplot ---
    fig, axes = plt.subplots(2, 1, figsize=(12, 10), sharex=True)
    fig.suptitle('Protein-Ligand Dissociation and Water Intrusion', fontsize=16, y=0.95)

    # Panel 1: Distance (still uses nanoseconds for this plot)
    axes[0].plot(time_ns, df["Distance (A)"], color='black', lw=2)
    axes[0].set_ylabel("Ligand-Site COM Distance (Å)", fontsize=12)
    axes[0].set_title("Ligand Dissociation", fontsize=14)
    axes[0].grid(True, linestyle='--', alpha=0.6)
    axes[0].set_ylim(bottom=0)  # Set y-axis to start at 0

    # Panel 2: Water Count
    axes[1].plot(time_ns, df["Water Count"], color='dodgerblue', lw=2)
    axes[1].set_ylabel("Number of Water Molecules", fontsize=12)
    axes[1].set_xlabel("Time (ns)", fontsize=12)
    axes[1].set_title("Water Intrusion into Binding Site", fontsize=14)
    axes[1].grid(True, linestyle='--', alpha=0.6)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    output_plot = "analysis_plot.png"
    plt.savefig(output_plot, dpi=600)
    print(f"Combined plot saved to {output_plot}")
    plt.show()


if __name__ == "__main__":
    # --- Hardcoded paths for debugging in an IDE like PyCharm ---
    folder_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_SIRAH/Take_2/"
    # --- USE THE .TPR FILE FOR TOPOLOGY ---
    topology_file_path = os.path.join(folder_dir, "md_0_1002ns.tpr")
    xtc_file_path = os.path.join(folder_dir, "md_2_1002ns.xtc")

    # The script no longer loops, but runs the analysis on the combined ligand group
    analyze_unbinding(topology_file_path, xtc_file_path)
