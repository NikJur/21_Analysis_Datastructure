# -*- coding: utf-8 -*-
"""
This script performs a focused hydrogen bond analysis within a pre-defined
protein binding site.

It generates an overall occupancy table and a single, combined timeline plot
that visualizes H-bond dynamics from multiple trajectories, with each
trajectory color-coded for direct comparison.
"""

import os
from collections import Counter
import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import yaml

# --- Configuration: Main Analysis ---
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/"
force_field = "CHARMM"
TAKE_FOLDERS = [f"Take_{i}" for i in range(1, 6)]
PDB_FILENAME = "md_0_1002ns.pdb"
XTC_FILENAME = "md_noWater_PBC_unwrapped_1000FRAMES.xtc"
YAML_PATH = os.path.join(BASE_DIR, "protein_names.yaml")
PROTEIN_OF_INTEREST = "RbsB"

# --- Configuration: Binding Site Definition ---
REF_FOLDER_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_AMBER/Take_5/"
REF_TOPOLOGY_PATH = os.path.join(REF_FOLDER_DIR, "md_0_1002ns.gro")
REF_XTC_PATH = os.path.join(REF_FOLDER_DIR, "md_2_1002ns.xtc")
LIGAND_SELECTION = "resname 0RB or resname ROH or resname BRIBP"
BINDING_SITE_CUTOFF_A = 4.0
RESIDUE_ID_OFFSET = 25

# --- Analysis Parameters ---
TOP_N_BONDS_TO_PLOT = 15
OUTPUT_PLOT_FILE = f"binding_site_hbond_timeline_{force_field}.png"


def define_binding_site_resids(ref_topo, ref_traj, ligand_sel, cutoff, offset):
    """Defines binding site from a reference simulation."""
    print("\n--- Defining Binding Site from Reference Simulation ---")
    try:
        ref_u = mda.Universe(ref_topo, ref_traj)
        print("Reference universe loaded successfully.")
    except Exception as e:
        print(f"Error loading reference files: {e}")
        return None
    ligand = ref_u.select_atoms(ligand_sel)
    if not ligand:
        print(f"Error: No ligand found in reference using selection: '{ligand_sel}'")
        return None
    ref_u.trajectory[0]
    site_atoms = ref_u.select_atoms(f"protein and around {cutoff} ({ligand_sel})")
    if not site_atoms:
        print(f"Warning: No protein atoms found within {cutoff} Å of the ligand.")
        return None
    original_resids = np.unique(site_atoms.resids)
    shifted_resids = original_resids + offset
    print(f"Binding site defined by {len(original_resids)} residues. Shifted resids: {list(shifted_resids)}")
    return set(shifted_resids)


def get_chain_id_for_protein(yaml_path, protein_name):
    """Reads a YAML file to find the chain ID for a given protein name."""
    print("\n--- Looking up Chain ID ---")
    if not os.path.exists(yaml_path):
        print(f"ERROR: YAML file not found at '{os.path.abspath(yaml_path)}'")
        return None
    with open(yaml_path, 'r') as f:
        data = yaml.safe_load(f)
    name_to_chain = {name: chain for chain, name in data.get('chain_labels', {}).items()}
    chain_id = name_to_chain.get(protein_name)
    if not chain_id:
        print(f"ERROR: Protein '{protein_name}' not found in '{yaml_path}'")
        return None
    print(f"Found protein '{protein_name}' on chain '{chain_id}'.")
    return chain_id


def get_bond_label(universe, donor_idx, acceptor_idx):
    """Creates a standardized, readable label for a hydrogen bond."""
    donor_atom = universe.atoms[donor_idx]
    acceptor_atom = universe.atoms[acceptor_idx]
    return f"{donor_atom.resname}{donor_atom.resid}-{donor_atom.name} — {acceptor_atom.resname}{acceptor_atom.resid}-{acceptor_atom.name}"


def find_continuous_blocks(frames):
    """Finds blocks of continuous integers in a sorted list of frames."""
    if len(frames) == 0:
        return []
    split_indices = np.where(np.diff(frames) > 1)[0] + 1
    frame_blocks = np.split(frames, split_indices)
    return [(block[0], block[-1]) for block in frame_blocks if len(block) > 0]


def analyze_and_summarize_hbonds(base_dir, take_folders, pdb, xtc, chain_id, site_resids, top_n):
    """
    First pass: find top H-bonds in the binding site, print summary, and return labels.
    """
    print("\n--- First Pass: Identifying Top Binding Site Hydrogen Bonds ---")
    global_bond_counts = Counter()
    total_frames = 0

    for take in take_folders:
        pdb_path = os.path.join(base_dir, take, pdb)
        xtc_path = os.path.join(base_dir, take, xtc)
        print(f"Scanning '{take}'...")

        if not all([os.path.exists(pdb_path), os.path.exists(xtc_path)]):
            continue

        u = mda.Universe(pdb_path, xtc_path)
        total_frames += len(u.trajectory)
        sel = f'protein and chainid {chain_id}'
        hba = HydrogenBondAnalysis(universe=u, donors_sel=f'{sel} and (name N* or name O*)',
                                   hydrogens_sel=f'{sel} and name H*',
                                   acceptors_sel=f'{sel} and (name O* or name N*)',
                                   update_selections=False)
        hba.run()

        for bond in hba.results.hbonds:
            donor_atom = u.atoms[int(bond[1])]
            acceptor_atom = u.atoms[int(bond[3])]
            if donor_atom.resid in site_resids and acceptor_atom.resid in site_resids:
                label = get_bond_label(u, int(bond[1]), int(bond[3]))
                global_bond_counts.update([label])

    if not global_bond_counts:
        return []

    print("\n--- Overall Binding Site Hydrogen Bond Occupancy ---")
    print(f"Total frames analyzed: {total_frames}")
    df = pd.DataFrame(global_bond_counts.items(), columns=['label', 'count'])
    df['occupancy'] = df['count'] / total_frames
    summary_df = df.sort_values(by='occupancy', ascending=False).reset_index(drop=True)

    print(f"\nTop {top_n} most persistent hydrogen bonds in binding site:")
    print(summary_df.head(top_n).to_string(
        index=False,
        formatters={'occupancy': '{:.3f}'.format, 'count': '{:d}'.format}
    ))

    top_labels = list(summary_df['label'].head(top_n))
    print(f"\nIdentified top {len(top_labels)} bonds for timeline plotting.")
    return top_labels


def plot_combined_timelines(all_plot_data, top_labels, take_folders):
    """
    Generates a single, combined timeline plot for all trajectories.
    """
    print(f"\n--- Generating Combined Timeline Plot ---")
    fig, ax = plt.subplots(figsize=(15, 10))

    # --- UPDATED --- Use the specified list of colors.
    # This list must have the same number of colors as there are Take_Folders.
    color_list = ['blue', 'orange', 'green', 'red', 'purple']
    color_map = {take: color for take, color in zip(take_folders, color_list)}

    # Define vertical positions and offsets for bars
    y_positions = {label: i for i, label in enumerate(top_labels)}
    num_takes = len(take_folders)
    offsets = np.linspace(-0.3, 0.3, num_takes)
    bar_height = 0.6 / num_takes

    # Plot the data for each take
    for i, take in enumerate(take_folders):
        if take in all_plot_data:
            for label, intervals in all_plot_data[take].items():
                y_pos = y_positions[label]
                ax.broken_barh(intervals, (y_pos + offsets[i], bar_height),
                               facecolors=color_map[take])

    # Create legend
    legend_patches = [mpatches.Patch(color=color_map[take], label=take) for take in take_folders]
    ax.legend(handles=legend_patches, bbox_to_anchor=(1.01, 1), loc='upper left')

    ax.set_yticks(range(len(top_labels)))
    ax.set_yticklabels(top_labels)
    ax.invert_yaxis()
    ax.set_xlabel("Time (ns)", fontsize=14)
    ax.set_ylabel("Hydrogen Bond", fontsize=14)
    ax.set_title(f"Binding Site H-Bond Timelines - {force_field}", fontsize=16, fontweight='bold')
    ax.grid(axis='x', linestyle='--', alpha=0.6)

    fig.tight_layout(rect=[0, 0, 0.9, 1])  # Adjust layout to make space for legend

    plt.savefig(OUTPUT_PLOT_FILE, dpi=600)
    print(f"Plot saved to '{OUTPUT_PLOT_FILE}'")
    plt.show()


def main():
    """Main orchestrator function."""
    site_resids = define_binding_site_resids(
        REF_TOPOLOGY_PATH, REF_XTC_PATH, LIGAND_SELECTION, BINDING_SITE_CUTOFF_A, RESIDUE_ID_OFFSET
    )
    if not site_resids:
        print("Aborting: failed to define binding site.")
        return

    chain_id = get_chain_id_for_protein(YAML_PATH, PROTEIN_OF_INTEREST)
    if not chain_id:
        print("Aborting: chain ID lookup failed.")
        return

    top_labels = analyze_and_summarize_hbonds(
        BASE_DIR, TAKE_FOLDERS, PDB_FILENAME, XTC_FILENAME, chain_id, site_resids, TOP_N_BONDS_TO_PLOT
    )
    if not top_labels:
        print("Analysis failed: No binding site H-bonds found.")
        return

    # --- Second Pass: Data Collection for Plotting ---
    print("\n--- Second Pass: Collecting Data for Combined Plot ---")
    all_plot_data = {}
    for take in TAKE_FOLDERS:
        pdb_path = os.path.join(BASE_DIR, take, PDB_FILENAME)
        xtc_path = os.path.join(BASE_DIR, take, XTC_FILENAME)
        if not all([os.path.exists(pdb_path), os.path.exists(xtc_path)]):
            print(f"Skipping '{take}': PDB or XTC file is missing.")
            continue

        print(f"Processing '{take}'...")
        u = mda.Universe(pdb_path, xtc_path)
        sel = f'protein and chainid {chain_id}'
        hba = HydrogenBondAnalysis(universe=u, donors_sel=f'{sel} and (name N* or name O*)',
                                   hydrogens_sel=f'{sel} and name H*',
                                   acceptors_sel=f'{sel} and (name O* or name N*)',
                                   update_selections=False)
        hba.run()

        records = []
        for bond in hba.results.hbonds:
            donor_atom = u.atoms[int(bond[1])]
            acceptor_atom = u.atoms[int(bond[3])]
            if donor_atom.resid in site_resids and acceptor_atom.resid in site_resids:
                records.append({
                    'frame': bond[0],
                    'label': get_bond_label(u, int(bond[1]), int(bond[3]))
                })

        take_plot_data = {}
        if records:
            df = pd.DataFrame(records)
            time_ns = u.trajectory.dt / 1000.0
            for label in top_labels:
                bond_frames = df[df['label'] == label]['frame'].values
                if len(bond_frames) > 0:
                    blocks = find_continuous_blocks(bond_frames)
                    intervals = [(s * time_ns, (e - s + 1) * time_ns) for s, e in blocks]
                    take_plot_data[label] = intervals
        all_plot_data[take] = take_plot_data

    # --- Final Step: Generate the single, combined plot ---
    if all_plot_data:
        plot_combined_timelines(all_plot_data, top_labels, TAKE_FOLDERS)

    print("\n--- Analysis Complete ---")


if __name__ == "__main__":
    main()