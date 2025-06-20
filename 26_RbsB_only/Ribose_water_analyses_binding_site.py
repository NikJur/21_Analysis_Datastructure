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

The script outputs:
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
from MDAnalysis.analysis.distances import distance_array
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from tqdm import tqdm
import warnings

# Suppress warnings from MDAnalysis for a cleaner output
warnings.filterwarnings('ignore', category=UserWarning, module='MDAnalysis')


def analyze_unbinding(topology_file, trajectory_file):
    """
    Main analysis function for a single ligand.

    Args:
        topology_file (str): Path to the TPR, GRO, or PDB file for topology.
        trajectory_file (str): Path to the XTC or TRR file for the trajectory.
    """
    print(f"\n{'=' * 50}")
    print(f"Starting analysis")
    print(f"{'=' * 50}")

    print(f"Loading universe from {topology_file} and {trajectory_file}...")
    try:
        u = mda.Universe(topology_file, trajectory_file)
    except Exception as e:
        print(f"Error loading files: {e}")
        return

    # --- Define Atom Selections (Customize these if needed) ---
    # This selection now treats 0RB and RON as components of a single ligand group.
    LIGAND_SELECTION = "resname 0RB or resname ROH or resname BRIBP"
    PROTEIN_SELECTION = "protein"
    WATER_SELECTION = "resname OPC or resname SOL"  # Re-introducing water selection

    # Define the binding site as protein residues within 5 Angstroms
    # of the ligand in the *first frame*.
    try:
        # Check if ligand exists first
        ligand_group = u.select_atoms(LIGAND_SELECTION)
        if ligand_group.n_atoms == 0:
            print(f"Warning: No atoms found for selection '{LIGAND_SELECTION}'. Skipping.")
            return

        binding_site_selection = f"({PROTEIN_SELECTION}) and around 3 ({LIGAND_SELECTION})"
        binding_site_group = u.select_atoms(binding_site_selection)

        if binding_site_group.n_atoms == 0:
            raise ValueError("Selection for binding site resulted in 0 atoms.")
        else:
            print(f"Number of Atoms in binding site = {binding_site_group.n_atoms}")
            print(binding_site_group)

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

    print(f"Analyzing trajectory...")
    # --- Iterate through the trajectory ---
    # By slicing the trajectory with [::100], we analyze every 100th frame.
    for ts in tqdm(u.trajectory[::100]):
        # 1. Calculate Protein-Ligand COM Distance
        ligand_com = ligand_group.center_of_mass()
        bindingsite_com = binding_site_group.center_of_mass()
        distance = np.linalg.norm(ligand_com - bindingsite_com)

        # 2. Count Water Molecules in the Binding Site "Shell"
        shell_selection = f"({WATER_SELECTION}) and around 2 ({binding_site_selection})"
        water_in_shell = u.select_atoms(shell_selection).n_residues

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

    # --- MODIFIED PLOT: Square plot of Ligand-Site COM Distance ---
    # Create figure and axes objects to have more control over the plot elements
    fig, ax = plt.subplots(figsize=(6, 4))

    ax.plot(time_us, distance_nm, color='green', lw=2)
    ax.set_xlabel("Time (µs)", fontsize=18)
    ax.set_ylabel("Δ (Ribose - Binding Site) (nm)", fontsize=16)
    ax.set_ylim(0, 13)
    ax.grid(True, linestyle='--', alpha=0.6)
    ax.tick_params(axis='both', labelsize=16) # Set tick label size

    # --- KEY CHANGE HERE ---
    # Set the y-axis major tick locator to ensure only integers are used.
    ax.yaxis.set_major_locator(mticker.MaxNLocator(integer=True))

    plt.tight_layout()
    # Save the new plot to a file
    new_plot_output = "distance_plot.png"
    plt.savefig(new_plot_output, dpi=600)
    print(f"Square distance plot saved to {new_plot_output}")
    # Show the plot as requested
    plt.show()

    # --- ORIGINAL PLOT: 2x1 subplot ---
    # Create a 2x1 subplot figure that shares the x-axis
    fig, axes = plt.subplots(2, 1, figsize=(12, 10), sharex=True)
    fig.suptitle('Protein-Ligand Dissociation and Water Intrusion', fontsize=16, y=0.95)

    # Panel 1: Distance (still uses nanoseconds for this plot)
    axes[0].plot(time_ns, df["Distance (A)"], color='black', lw=2)
    axes[0].set_ylabel("Ligand-Site COM Distance (Å)", fontsize=12)
    axes[0].set_title("Ligand Dissociation", fontsize=14)
    axes[0].grid(True, linestyle='--', alpha=0.6)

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
    folder_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_AMBER/Take_7"
    topology_file_path = os.path.join(folder_dir, "md_0_1002ns.gro")
    xtc_file_path = os.path.join(folder_dir, "md_2_1002ns.xtc")

    # The script no longer loops, but runs the analysis on the combined ligand group
    analyze_unbinding(topology_file_path, xtc_file_path)
