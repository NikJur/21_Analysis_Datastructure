#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Combines analysis of Protein-Ligand Unbinding and Protein Opening Angle.

This script merges the functionalities of two separate analysis scripts to
generate a single, correlated plot for a specific GROMACS trajectory.

It calculates and plots:
1.  Protein-Ligand center-of-mass (COM) distance over time.
2.  Protein opening angle over time, measured between three specified atoms.

Both data series are smoothed using a 50-point (approx. 50 ns) running
window average to clarify underlying trends.

The script outputs a single plot ('combined_distance_angle_plot.png') with two
y-axes to visualize the correlation between these two metrics for the
'CHARMM 2DRI_withRibose Take_1' simulation.
"""

import os
import MDAnalysis as mda
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from tqdm import tqdm
import warnings

# Suppress common warnings from MDAnalysis for a cleaner output
warnings.filterwarnings('ignore', category=UserWarning, module='MDAnalysis')


def running_average(data, window_size):
    """
    Calculates the running average of a 1D array using convolution.

    Args:
        data (np.ndarray): The input data array.
        window_size (int): The size of the moving window.

    Returns:
        np.ndarray: The smoothed data array.
    """
    return np.convolve(data, np.ones(window_size) / window_size, mode='valid')


def analyze_com_distance(topology_file, trajectory_file):
    """
    Calculates the center-of-mass distance between the ligand and the binding site.
    Adapted from the first user-provided script.

    Args:
        topology_file (str): Path to the TPR, GRO, or PDB file for topology.
        trajectory_file (str): Path to the XTC or TRR file for the trajectory.

    Returns:
        tuple: A tuple containing:
            - np.ndarray: Time values in microseconds (µs).
            - np.ndarray: COM distance values in nanometers (nm).
    """
    print("--- Starting COM Distance Analysis ---")
    try:
        u = mda.Universe(topology_file, trajectory_file)
    except Exception as e:
        print(f"Error loading files for COM analysis: {e}")
        return None, None

    # --- Define Atom Selections (from original script) ---
    LIGAND_SELECTION = "resname 0RB or resname ROH or resname BRIBP"
    PROTEIN_SELECTION = "protein"

    ligand_group = u.select_atoms(LIGAND_SELECTION)
    if ligand_group.n_atoms == 0:
        print(f"Warning: No atoms found for ligand selection '{LIGAND_SELECTION}'. Skipping COM analysis.")
        return None, None

    # Define binding site based on proximity to the ligand in the first frame
    binding_site_selection = f"({PROTEIN_SELECTION}) and around 3 ({LIGAND_SELECTION})"
    binding_site_group = u.select_atoms(binding_site_selection)
    if binding_site_group.n_atoms == 0:
        print(f"Warning: No atoms found for binding site selection '{binding_site_selection}'. Skipping COM analysis.")
        return None, None

    print(
        f"COM Analysis: Ligand atoms = {ligand_group.n_atoms}, Binding site residues = {binding_site_group.n_residues}")

    # --- Iterate through trajectory and calculate distance ---
    results = []
    # Analyze every 100th frame for efficiency, matching the original script
    for ts in tqdm(u.trajectory[::10], desc="Analyzing COM Distance"):
        ligand_com = ligand_group.center_of_mass()
        bindingsite_com = binding_site_group.center_of_mass()
        distance = np.linalg.norm(ligand_com - bindingsite_com)
        results.append({"Time (ps)": ts.time, "Distance (A)": distance})

    if not results:
        return None, None

    df = pd.DataFrame(results)
    time_us = df["Time (ps)"] / 1000000.0
    distance_nm = df["Distance (A)"] / 10.0

    print("--- COM Distance Analysis Complete ---")
    return time_us.to_numpy(), distance_nm.to_numpy()


def calculate_angle_from_atoms(atom1, atom2, atom3):
    """Calculates the angle between three MDAnalysis atoms."""
    coord1, coord2, coord3 = atom1.position, atom2.position, atom3.position
    vector1, vector2 = coord1 - coord2, coord3 - coord2
    # Normalize vectors to prevent floating point errors
    vector1_norm = np.linalg.norm(vector1)
    vector2_norm = np.linalg.norm(vector2)
    if vector1_norm == 0 or vector2_norm == 0:
        return np.nan  # Return NaN if a vector has zero length
    cos_theta = np.dot(vector1, vector2) / (vector1_norm * vector2_norm)
    # Clamp the value to the valid range for arccos to avoid domain errors
    cos_theta = np.clip(cos_theta, -1.0, 1.0)
    return np.degrees(np.arccos(cos_theta))


def analyze_opening_angle(directory, pdb_file, xtc_file, primary_set, fallback_set):
    """
    Calculates the opening angle of the protein over a trajectory.
    Adapted from the second user-provided script.

    Args:
        directory (str): Path to the folder containing the trajectory files.
        pdb_file (str): Name of the PDB file.
        xtc_file (str): Name of the XTC file.
        primary_set (list): Atom selection criteria for the angle calculation.
        fallback_set (list): Fallback selection if the primary set fails.

    Returns:
        tuple: A tuple containing:
            - np.ndarray: Time values in microseconds (µs).
            - np.ndarray: Angle values in degrees (°).
    """
    print("\n--- Starting Opening Angle Analysis ---")
    pdb_path = os.path.join(directory, pdb_file)
    xtc_path = os.path.join(directory, xtc_file)

    try:
        u = mda.Universe(pdb_path, xtc_path)
        chain = u.select_atoms("protein")
    except Exception as e:
        print(f"Error loading files for angle analysis: {e}")
        return None, None

    try:
        # Attempt to select atoms using the primary set
        atom1 = \
        chain.select_atoms(f"resname {primary_set[0][0]} and resid {primary_set[0][1]} and name {primary_set[0][2]}")[0]
        atom2 = \
        chain.select_atoms(f"resname {primary_set[1][0]} and resid {primary_set[1][1]} and name {primary_set[1][2]}")[0]
        atom3 = \
        chain.select_atoms(f"resname {primary_set[2][0]} and resid {primary_set[2][1]} and name {primary_set[2][2]}")[0]
    except IndexError:
        print("Primary atom set not found. Using fallback set for angle calculation.")
        try:
            # If primary fails, use the fallback set
            atom1 = chain.select_atoms(
                f"resname {fallback_set[0][0]} and resid {fallback_set[0][1]} and name {fallback_set[0][2]}")[0]
            atom2 = chain.select_atoms(
                f"resname {fallback_set[1][0]} and resid {fallback_set[1][1]} and name {fallback_set[1][2]}")[0]
            atom3 = chain.select_atoms(
                f"resname {fallback_set[2][0]} and resid {fallback_set[2][1]} and name {fallback_set[2][2]}")[0]
        except IndexError:
            print("Error: Fallback atom set also not found. Cannot calculate angle.")
            return None, None

    # --- Iterate through trajectory and calculate angle ---
    times, angles = [], []
    for ts in tqdm(u.trajectory, desc="Analyzing Opening Angle"):
        times.append(ts.time / 1_000_000)  # Convert ps to µs
        angles.append(calculate_angle_from_atoms(atom1, atom2, atom3))

    print("--- Opening Angle Analysis Complete ---")
    return np.array(times), np.array(angles)


if __name__ == "__main__":
    # --- Define paths for the specific 'CHARMM 2DRI_withRibose Take_1' simulation ---
    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_SIRAH/Take_6/"
    com_topology_file = os.path.join(base_dir, "md_0_1002ns.gro")
    com_xtc_file = os.path.join(base_dir, "md_2_1002ns.xtc")
    angle_pdb_file = "md_0_1002ns.pdb"
    angle_xtc_file = "md_noWater_PBC_unwrapped_1000FRAMES.xtc"

    # --- Define atom selection sets for angle calculation ---
    primary_set = [("LEU", 37, "CA"), ("ASP", 264, "CA"), ("GLN", 160, "CA")]
    fallback_set = [("LEU", 62, "CA"), ("ASP", 289, "CA"), ("GLN", 185, "CA")]

    # --- Run both analyses ---
    time_dist, distance_nm = analyze_com_distance(com_topology_file, com_xtc_file)
    time_angle, angle_deg = analyze_opening_angle(base_dir, angle_pdb_file, angle_xtc_file, primary_set, fallback_set)

    # --- Create the combined plot ---
    if time_dist is None or time_angle is None:
        print("\nCould not generate plot due to errors in the analysis steps.")
    else:
        # --- NEW: Apply 50-point running average to both datasets ---
        window_size = 50
        print(f"\nApplying a {window_size}-point (approx. 50 ns) running average to smooth data...")

        # Average the data
        avg_distance_nm = running_average(distance_nm, window_size)
        avg_angle_deg = running_average(angle_deg, window_size)

        # Adjust the time arrays to match the length of the averaged data.
        # The convolve 'valid' mode returns an array of length N - M + 1,
        # so we chop off the first M-1 points from the time array to align them.
        time_dist_avg = time_dist[window_size - 1:]
        time_angle_avg = time_angle[window_size - 1:]

        print("Generating combined plot...")
        fig, ax1 = plt.subplots(figsize=(10, 7))

        # Plot 1: Smoothed COM Distance on the left y-axis
        color1 = 'black'
        ax1.set_xlabel("Time (µs)", fontsize=28)
        ax1.set_ylabel("Δ (Ribose - Binding Site) (nm)", fontsize=28, color=color1)
        ax1.plot(time_dist_avg, avg_distance_nm, color=color1, lw=2.5, linestyle='--', label="Ligand Distance (50ns avg)")
        ax1.tick_params(axis='y', labelcolor=color1, labelsize=28)
        ax1.tick_params(axis='x', labelsize=28)
        ax1.set_ylim(0, 6)  # CHARMM1
        # ax1.set_ylim(0, 7)  # AMBER7
        ax1.grid(True, linestyle='--', alpha=0.6)

        # Create a second y-axis that shares the same x-axis
        ax2 = ax1.twinx()

        # Plot 2: Smoothed Opening Angle on the right y-axis
        # color2 = 'green'     #AMBER7 green
        color2 = 'purple'     #CHARMM1 purple
        # color2 = 'C0'     #SIRAH 2 C0

        ax2.set_ylabel("Opening Angle (°)", fontsize=28, color=color2)
        ax2.plot(time_angle_avg, avg_angle_deg, color=color2, lw=2.5, label="Opening Angle (50ns avg)")
        ax2.tick_params(axis='y', labelcolor=color2, labelsize=28)
        ax2.set_ylim(68, 100)  # CHARMM1
        # ax2.set_ylim(66, 110)  # AMBER7


        # Set title and layout
        plt.title(
            "Ligand Dissociation vs. Protein Opening Angle\n(CHARMM 2DRI_withRibose Take_1, 50ns running average)",
            fontsize=10, pad=20)
        fig.tight_layout()

        # Save the plot to a file
        output_file = "combined_distance_angle_plot_averaged.png"
        plt.savefig(output_file, dpi=600)
        print(f"Combined plot saved to {output_file}")

        # Display the plot
        plt.show()
