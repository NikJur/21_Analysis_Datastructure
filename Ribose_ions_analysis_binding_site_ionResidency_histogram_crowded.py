#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Computes the longest residency time of individual ions (e.g., Na+, Cl-)
within a protein binding site from a GROMACS trajectory.

This version first defines a binding site from a reference simulation
containing a ligand, and then uses that static site definition to analyze
a second, different trajectory (e.g., one without the ligand).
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


def define_binding_site_from_reference(ref_topology, ref_trajectory):
    """
    Defines the binding site from a reference simulation containing a ligand.

    Args:
        ref_topology (str): Path to the reference topology file (.gro, .pdb).
        ref_trajectory (str): Path to the reference trajectory file (.xtc).

    Returns:
        mda.AtomGroup: The AtomGroup of binding site atoms, or None if setup fails.
    """
    print(f"\n{'=' * 50}")
    print("Step 1: Defining Binding Site from Reference Simulation")
    print(f"{'=' * 50}")
    try:
        ref_u = mda.Universe(ref_topology, ref_trajectory)
    except Exception as e:
        print(f"Error loading reference files: {e}")
        return None

    # --- Selections for the reference system ---
    # This selection may need to be adjusted based on your ligand's residue name.
    LIGAND_SELECTION = "resname 0RB or resname ROH or resname BRIBP"
    PROTEIN_SELECTION = "protein"

    ligand = ref_u.select_atoms(LIGAND_SELECTION)
    if len(ligand) == 0:
        print(f"Error: No ligand found in reference simulation using '{LIGAND_SELECTION}'.")
        return None
    print(f"Found {ligand.n_atoms} ligand atoms in reference.")

    # --- Define the binding site based on proximity to the ligand in the first frame ---
    BINDING_SITE_DEFINITION_CUTOFF = 4.0  # Angstroms
    ref_u.trajectory[0] # Go to the first frame
    binding_site_atoms = ref_u.select_atoms(
        f"({PROTEIN_SELECTION}) and around {BINDING_SITE_DEFINITION_CUTOFF} ({LIGAND_SELECTION})")

    if binding_site_atoms.n_atoms == 0:
        print(f"Warning: No protein atoms found near the ligand in the reference simulation.")
        return None

    print(f"Binding site defined with {binding_site_atoms.n_atoms} atoms.")
    return binding_site_atoms


def analyze_ion_residency(topology_file, trajectory_file, binding_site_atoms, stride=100):
    """
    Analyzes ion residency time in a pre-defined protein binding site.

    Args:
        topology_file (str): Path to the topology file to be analyzed.
        trajectory_file (str): Path to the trajectory file to be analyzed.
        binding_site_atoms (mda.AtomGroup): The atoms defining the binding site.
        stride (int): Analyze every Nth frame of the trajectory.
    """
    print(f"\n{'=' * 50}")
    print("Step 2: Analyzing Ion Residency in Target Simulation")
    print(f"{'=' * 50}")

    # The universe is passed in with the binding_site_atoms already selected
    u = binding_site_atoms.universe
    print(f"Target trajectory contains {len(u.trajectory)} frames.")

    # --- Atom Selections for the target system ---
    # Select Sodium (NA) and Chloride (CL) ions. Adjust if your force field uses different names (e.g., Na+, Cl-).
    ION_SELECTION = "resname Na+ Cl-"

    all_ions = u.select_atoms(ION_SELECTION)
    if not all_ions:
        print(f"Error: No ions found in target simulation using '{ION_SELECTION}'. Check topology.")
        return

    # For monatomic ions, each ion is its own residue. We track them by their resid.
    ion_resids = np.unique(all_ions.resids)
    print(f"Found {len(ion_resids)} unique ions in target system to track.")

    # --- Track Ion Presence Over Time ---
    presence_dict = {resid: [] for resid in ion_resids}
    RESIDENCY_CUTOFF = 3.5  # Angstroms

    print(f"Tracking ion presence within {RESIDENCY_CUTOFF} Å of the pre-defined binding site...")
    print(f"Analyzing every {stride} frames...")

    for ts in tqdm(u.trajectory[::stride]):
        # Select ions where any atom of the ion's residue is within the cutoff of the binding site
        ions_in_site = u.select_atoms(
            f"byres ({ION_SELECTION} and around {RESIDENCY_CUTOFF} group binding_site)",
            binding_site=binding_site_atoms
        )
        current_resids_in_site = set(ions_in_site.resids)

        for resid in ion_resids:
            presence_dict[resid].append(1 if resid in current_resids_in_site else 0)

    # --- Compute and Save Results ---
    results = []
    time_per_step_ps = u.trajectory.dt * stride
    print(f"\nCalculation based on an effective time step of {time_per_step_ps:.2f} ps.")

    for resid, presence in presence_dict.items():
        if not any(presence):
            continue
        continuous_blocks = get_continuous_blocks(presence)
        if continuous_blocks:
            max_block = max(continuous_blocks)
            max_time_ps = max_block * time_per_step_ps
            ion_name = u.select_atoms(f"resid {resid}").resnames[0] # Get the name like 'NA' or 'CL'
            results.append({
                "Ion_Name": ion_name,
                "Resid": resid,
                "Max_Contiguous_Frames": max_block,
                "Max_Residency_Time_ps": max_time_ps,
                "Max_Residency_Time_ns": max_time_ps / 1000.0,
                "Max_Residency_Time_us": max_time_ps / 1000000.0
            })

    if not results:
        print("No ions were observed within the binding site.")
        return

    df = pd.DataFrame(results)
    df = df.sort_values("Max_Residency_Time_ns", ascending=False)

    output_csv = "ion_residency_times.csv"
    df.to_csv(output_csv, index=False)
    print(f"\nTop 5 longest residency times:")
    print(df.head())
    print(f"\nFull residency times saved to: {output_csv}")

    # --- Plotting ---
    plt.figure(figsize=(6, 6))
    plt.hist(df["Max_Residency_Time_us"], bins=50, color='coral', edgecolor='black')
    plt.xlabel("Max. Contiguous Residency Time (µs)", fontsize=22)
    plt.ylabel("Number of Ions", fontsize=22)
    plt.xlim(0.0,0.5)
    plt.ylim(0,10)
    # plt.title("Ion Residency Time Distribution", fontsize=22)
    plt.tick_params(axis='both', which='major', labelsize=22)
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.tight_layout()

    output_plot = "ion_residency_histogram_crowded.png"
    plt.savefig(output_plot, dpi=600)
    print(f"Plot saved to: {output_plot}")
    plt.show()


if __name__ == "__main__":
    # --- IMPORTANT: Set your file paths here ---

    # --- Part 1: Path to the REFERENCE simulation (with ligand) ---
    # This is the simulation used to define the binding site.
    ref_folder_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_AMBER/Take_5/"
    ref_topology_path = os.path.join(ref_folder_dir, "md_0_1002ns.gro")
    ref_xtc_path = os.path.join(ref_folder_dir, "md_2_1002ns.xtc")

    # --- Part 2: Path to the TARGET simulation to be analyzed ---
    # This is the simulation you want to analyze for ion residency.
    target_folder_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_5/"
    target_topology_path = os.path.join(target_folder_dir, "md_0_1002ns.tpr")
    target_xtc_path = os.path.join(target_folder_dir, "md_2_1002ns.xtc")

    # --- Execute the analysis ---
    # First, define the binding site using the reference simulation.
    binding_site_atoms_ref = define_binding_site_from_reference(ref_topology_path, ref_xtc_path)

    # If the binding site was defined successfully, analyze the target trajectory.
    if binding_site_atoms_ref:
        # Before analyzing, we must re-select the binding site atoms in the context of the *new* universe.
        # This is crucial if atom indices or numbering differ between the two simulations.
        # We create a selection string based on residue IDs from the reference.

        original_resids = np.unique(binding_site_atoms_ref.resids)

        # !! IMPORTANT !!
        # If your reference and target simulations have different protein residue numbering,
        # you may need to apply an offset.
        resid_offset = 25
        shifted_resids = original_resids + resid_offset
        resids_str = ' '.join(map(str, shifted_resids))

        # We load the target universe to make the final selection
        print("\nLoading target universe for analysis...")
        target_universe = mda.Universe(target_topology_path, target_xtc_path)
        final_binding_site_selection_str = f"resid {resids_str}"
        final_binding_site_atoms = target_universe.select_atoms(final_binding_site_selection_str)

        print(f"Applying selection string to target: '{final_binding_site_selection_str}'")
        print(f"Selected {final_binding_site_atoms.n_atoms} atoms in the target simulation for the binding site.")

        if final_binding_site_atoms.n_atoms == 0:
            print("\nError: Could not find any binding site residues in the target simulation.")
            print("Please check that residue numbering and the `resid_offset` are correct.")
        else:
            # Run the analysis for ion residency
            analyze_ion_residency(
                target_topology_path,
                target_xtc_path,
                final_binding_site_atoms,
                stride=100
            )
