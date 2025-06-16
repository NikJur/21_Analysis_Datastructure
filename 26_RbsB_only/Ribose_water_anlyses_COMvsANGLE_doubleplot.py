#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Combines analysis of Protein-Ligand Unbinding and Protein Opening Angle.

This script merges the functionalities of two separate analysis scripts to
generate a single, correlated plot for a specific GROMACS trajectory.

It calculates and plots:
1.  Protein-Ligand center-of-mass (COM) distance over time.
2.  Protein opening angle over time, measured between three specified atoms.

*** VERSION 5 UPDATE ***
- Trajectory analysis is now performed on every 100th frame (`::100`).
- The running average window has been adjusted to 5 points to maintain a 50ns
  smoothing window with the new sampling rate.
- The plot title is now generated dynamically from the input directory path
  to include the force field and take name (e.g., 'SIRAH_Take_6').

*** VERSION 4 UPDATE ***
This version fixes an atom number mismatch error by using the same full-system
topology and trajectory for both analyses.

*** VERSION 3 UPDATE ***
This version fixes a bug where angle analysis failed by ensuring a topology
file with full bond information (e.g., .tpr) is used for all PBC wrapping.

*** VERSION 2 UPDATE ***
This version incorporates an on-the-fly trajectory transformation workflow
to correct for Periodic Boundary Conditions (PBCs).
"""

import os
import MDAnalysis as mda
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from tqdm import tqdm
import warnings

# --- VERSION-COMPATIBLE TRANSFORMS IMPORT ---
try:
    from MDAnalysis.analysis import transforms
except ImportError:
    from MDAnalysis.transformations import wrap, unwrap, center_in_box

    class_transforms = None
else:
    class_transforms = transforms

# Suppress common warnings from MDAnalysis for a cleaner output
warnings.filterwarnings('ignore', category=UserWarning, module='MDAnalysis')
warnings.filterwarnings('ignore', category=DeprecationWarning)


def running_average(data, window_size):
    """Calculates the running average of a 1D array using convolution."""
    return np.convolve(data, np.ones(window_size) / window_size, mode='valid')


def apply_pbc_transformations(universe, protein_selection, ligand_selection):
    """Applies the PBC transformation workflow to a given Universe object."""
    print("Applying on-the-fly PBC transformations...")
    complex_selection = f"({protein_selection}) or ({ligand_selection})"
    complex_group = universe.select_atoms(complex_selection)

    if complex_group.n_atoms == 0:
        print(f"Error: No atoms found for complex selection '{complex_selection}'.")
        return universe

    if class_transforms:
        workflow = [
            class_transforms.unwrap(complex_group),
            class_transforms.center_in_box(complex_group, center='geometry'),
            class_transforms.wrap(universe.atoms, compound='residues')
        ]
    else:
        workflow = [
            unwrap(complex_group),
            center_in_box(complex_group, center='geometry'),
            wrap(universe.atoms, compound='residues')
        ]
    universe.trajectory.add_transformations(*workflow)
    print("PBC transformations applied successfully.")
    return universe


def analyze_com_distance(topology_file, trajectory_file):
    """Calculates the COM distance between the ligand and the binding site."""
    print("--- Starting COM Distance Analysis ---")
    try:
        u = mda.Universe(topology_file, trajectory_file)
    except Exception as e:
        print(f"Error loading files for COM analysis: {e}")
        return None, None

    LIGAND_SELECTION = "resname 0RB or resname ROH or resname BRIBP"
    PROTEIN_SELECTION = "protein"

    u = apply_pbc_transformations(u, PROTEIN_SELECTION, LIGAND_SELECTION)

    ligand_group = u.select_atoms(LIGAND_SELECTION)
    if ligand_group.n_atoms == 0:
        print(f"Warning: No ligand atoms found. Skipping COM analysis.")
        return None, None

    u.trajectory[0]
    binding_site_selection = f"({PROTEIN_SELECTION}) and around 3 group ligand_ref"
    binding_site_group = u.select_atoms(binding_site_selection, ligand_ref=ligand_group)

    if binding_site_group.n_atoms == 0:
        print(f"Warning: No binding site atoms found. Skipping COM analysis.")
        return None, None

    print(
        f"COM Analysis: Ligand atoms = {ligand_group.n_atoms}, Binding site residues = {binding_site_group.n_residues}")

    results = []
    # --- CHANGE: Analyze every 100th frame ---
    for ts in tqdm(u.trajectory[::100], desc="Analyzing COM Distance"):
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
    vector1_norm = np.linalg.norm(vector1)
    vector2_norm = np.linalg.norm(vector2)
    if vector1_norm == 0 or vector2_norm == 0:
        return np.nan
    cos_theta = np.dot(vector1, vector2) / (vector1_norm * vector2_norm)
    cos_theta = np.clip(cos_theta, -1.0, 1.0)
    return np.degrees(np.arccos(cos_theta))


def analyze_opening_angle(topology_file, xtc_file, primary_set, fallback_set):
    """Calculates the opening angle of the protein over a trajectory."""
    print("\n--- Starting Opening Angle Analysis ---")
    try:
        u = mda.Universe(topology_file, xtc_file)
    except Exception as e:
        print(f"Error loading files for angle analysis: {e}")
        return None, None

    LIGAND_SELECTION = "resname 0RB or resname ROH or resname BRIBP"
    PROTEIN_SELECTION = "protein"

    u = apply_pbc_transformations(u, PROTEIN_SELECTION, LIGAND_SELECTION)

    chain = u.select_atoms("protein")

    try:
        atom1 = \
        chain.select_atoms(f"resname {primary_set[0][0]} and resid {primary_set[0][1]} and name {primary_set[0][2]}")[0]
        atom2 = \
        chain.select_atoms(f"resname {primary_set[1][0]} and resid {primary_set[1][1]} and name {primary_set[1][2]}")[0]
        atom3 = \
        chain.select_atoms(f"resname {primary_set[2][0]} and resid {primary_set[2][1]} and name {primary_set[2][2]}")[0]
    except IndexError:
        print("Primary atom set not found. Using fallback set.")
        try:
            atom1 = chain.select_atoms(
                f"resname {fallback_set[0][0]} and resid {fallback_set[0][1]} and name {fallback_set[0][2]}")[0]
            atom2 = chain.select_atoms(
                f"resname {fallback_set[1][0]} and resid {fallback_set[1][1]} and name {fallback_set[1][2]}")[0]
            atom3 = chain.select_atoms(
                f"resname {fallback_set[2][0]} and resid {fallback_set[2][1]} and name {fallback_set[2][2]}")[0]
        except IndexError:
            print("Error: Fallback atom set also not found. Cannot calculate angle.")
            return None, None

    print(
        f"Angle calculation atoms selected: {atom1.name} {atom1.resid}, {atom2.name} {atom2.resid}, {atom3.name} {atom3.resid}")

    times, angles = [], []
    # --- CHANGE: Analyze every 100th frame ---
    for ts in tqdm(u.trajectory[::100], desc="Analyzing Opening Angle"):
        times.append(ts.time / 1_000_000)
        angles.append(calculate_angle_from_atoms(atom1, atom2, atom3))

    print("--- Opening Angle Analysis Complete ---")
    return np.array(times), np.array(angles)


if __name__ == "__main__":
    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_SIRAH/Take_6/"

    topology_file = os.path.join(base_dir, "md_0_1002ns.tpr")

    full_system_xtc = os.path.join(base_dir, "md_2_1002ns.xtc")

    primary_set = [("LEU", 37, "CA"), ("ASP", 264, "CA"), ("GLN", 160, "CA")]
    fallback_set = [("LEU", 62, "CA"), ("ASP", 289, "CA"), ("GLN", 185, "CA")]

    # --- Run both analyses using the same consistent file pairs ---
    time_dist, distance_nm = analyze_com_distance(topology_file, full_system_xtc)
    time_angle, angle_deg = analyze_opening_angle(topology_file, full_system_xtc, primary_set, fallback_set)

    # --- Create the combined plot ---
    if time_dist is None or time_angle is None:
        print("\nCould not generate plot due to errors in the analysis steps.")
    else:
        # --- CHANGE: Window size is now 5 for a 50ns average with ::100 sampling ---
        window_size = 5
        print(f"\nApplying a {window_size}-point (50 ns) running average to smooth data...")

        avg_distance_nm = running_average(distance_nm, window_size)
        avg_angle_deg = running_average(angle_deg, window_size)

        time_dist_avg = time_dist[window_size - 1:]
        time_angle_avg = time_angle[window_size - 1:]

        # --- CHANGE: Dynamically generate plot title ---
        try:
            path_parts = [part for part in base_dir.split(os.sep) if part]
            ff_take_name = "_".join(path_parts[-2:])
        except IndexError:
            ff_take_name = "Unknown"
        plot_title = f"Ligand Dissociation vs. Opening Angle ({ff_take_name})\n(50ns averaged)"

        print("Generating combined plot...")
        fig, ax1 = plt.subplots(figsize=(10, 7))

        color1 = 'black'
        ax1.set_xlabel("Time (µs)", fontsize=28)
        ax1.set_ylabel("Δ (Ribose - Binding Site) (nm)", fontsize=28, color=color1)
        ax1.plot(time_dist_avg, avg_distance_nm, color=color1, lw=2.5, linestyle='--',
                 label="Ligand Distance (50ns avg)")
        ax1.tick_params(axis='y', labelcolor=color1, labelsize=28)
        ax1.tick_params(axis='x', labelsize=28)
        ax1.set_ylim(0, 6)     #
        # ax1.set_ylim(0, 5.5)     #SIRAH 3
        ax1.grid(True, linestyle='--', alpha=0.6)

        ax2 = ax1.twinx()

        # color2 = 'purple'  #CHARMM Take 1
        color2 = 'palevioletred'  #SIRAH Take 6
        # color2 = 'orange'  #SIRAH Take 4
        # color2 = 'red'  #SIRAH Take 3
        # color2 = 'C0'  #SIRAH Take 2
        # color2 = 'green'  #AMBER Take 7



        ax2.set_ylabel("Opening Angle (°)", fontsize=28, color=color2)
        ax2.plot(time_angle_avg, avg_angle_deg, color=color2, lw=2.5, label="Opening Angle (50ns avg)")
        ax2.tick_params(axis='y', labelcolor=color2, labelsize=28)
        ax2.set_ylim(66, 125)


        plt.title(plot_title, fontsize=12, pad=20)
        fig.tight_layout()

        output_file = "combined_distance_angle_plot_averaged.png"
        plt.savefig(output_file, dpi=600)
        print(f"Combined plot saved to {output_file}")

        plt.show()
