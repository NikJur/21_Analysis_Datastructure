# -*- coding: utf-8 -*-
"""
This script performs a focused hydrogen bond analysis across multiple
trajectories and multiple force field (FF) setups.

It first determines a global list of the most frequent hydrogen bonds across
all FFs combined. It then uses this list to generate a consistent timeline
plot for each FF, allowing for direct comparison.
This version correctly looks for a separate protein_names.yaml in each FF directory.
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

# --- Central Configuration ---
FF_CONFIGS = [
    {
        "name": "SIRAH",
        "base_dir": "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/",
        "pdb": "md_0_1Mu.pdb",
        "xtc": "md_noWater_PBC_unwrapped_1000FRAMES.xtc",
    },
    {
        "name": "AMBER",
        "base_dir": "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/",
        "pdb": "md_0_1002ns.pdb",
        "xtc": "md_noWater_PBC_unwrapped_1000FRAMES.xtc",
    },
    {
        "name": "CHARMM",
        "base_dir": "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/",
        "pdb": "md_0_1002ns.pdb",
        "xtc": "md_noWater_PBC_unwrapped_1000FRAMES.xtc",
    }
]
TAKE_FOLDERS = [f"Take_{i}" for i in range(1, 6)]
PROTEIN_OF_INTEREST = "RbsB"
TOP_N_BONDS_TO_PLOT = 15

# --- Shared Configuration: Binding Site Definition ---
REF_FOLDER_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_AMBER/Take_5/"
REF_TOPOLOGY_PATH = os.path.join(REF_FOLDER_DIR, "md_0_1002ns.gro")
REF_XTC_PATH = os.path.join(REF_FOLDER_DIR, "md_2_1002ns.xtc")
LIGAND_SELECTION = "resname 0RB or resname ROH or resname BRIBP"
BINDING_SITE_CUTOFF_A = 4.0
RESIDUE_ID_OFFSET = 25


# --- Helper Functions ---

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
        return None
    ref_u.trajectory[0]
    site_atoms = ref_u.select_atoms(f"protein and around {cutoff} ({ligand_sel})")
    if not site_atoms:
        return None
    original_resids = np.unique(site_atoms.resids)
    shifted_resids = original_resids + offset
    print(f"Binding site defined by {len(original_resids)} residues. Shifted resids: {list(shifted_resids)}")
    return set(shifted_resids)


def get_chain_id_for_protein(yaml_path, protein_name):
    """Reads a YAML file to find the chain ID."""
    print(f"\n--- Looking up Chain ID from '{yaml_path}' ---")
    if not os.path.exists(yaml_path):
        print(f"ERROR: YAML file not found at '{os.path.abspath(yaml_path)}'")
        return None
    with open(yaml_path, 'r') as f:
        data = yaml.safe_load(f)
    name_to_chain = {name: chain for chain, name in data.get('chain_labels', {}).items()}
    chain_id = name_to_chain.get(protein_name)
    if not chain_id:
        print(f"ERROR: Protein '{protein_name}' not found.")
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


# --- Core Logic Functions ---

def get_global_top_bonds(ff_configs, site_resids, top_n):
    """
    First pass across ALL FFs: find top H-bonds, print summary, and return labels.
    """
    print(f"\n{'=' * 70}\n--- Global First Pass: Identifying Top Bonds Across All FFs ---\n{'=' * 70}")
    global_bond_counts = Counter()
    total_frames = 0

    for config in ff_configs:
        print(f"\nScanning Force Field: {config['name']}")

        # CORRECTED: Look up chain ID for each FF
        yaml_path = os.path.join(config['base_dir'], "protein_names.yaml")
        chain_id = get_chain_id_for_protein(yaml_path, PROTEIN_OF_INTEREST)
        if not chain_id:
            print(f"Warning: Could not find chain ID for {config['name']}. Skipping this FF.")
            continue

        base_dir, pdb, xtc = config['base_dir'], config['pdb'], config['xtc']
        for take in TAKE_FOLDERS:
            pdb_path = os.path.join(base_dir, take, pdb)
            xtc_path = os.path.join(base_dir, take, xtc)
            print(f"  - Scanning '{take}'...")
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

    print("\n--- Global Overall Binding Site Hydrogen Bond Occupancy ---")
    df = pd.DataFrame(global_bond_counts.items(), columns=['label', 'count'])
    df['occupancy'] = df['count'] / total_frames
    summary_df = df.sort_values(by='occupancy', ascending=False).reset_index(drop=True)

    print(f"Top {top_n} most persistent hydrogen bonds across all FFs:")
    print(summary_df.head(top_n).to_string(index=False, formatters={'occupancy': '{:.3f}'.format}))

    return list(summary_df['label'].head(top_n))


def plot_combined_timelines(all_plot_data, top_labels, ff_name):
    """
    Generates a single, combined timeline plot for one force field.
    """
    print(f"\n--- Generating Combined Plot for {ff_name} ---")
    fig, ax = plt.subplots(figsize=(15, 10))

    color_list = ['blue', 'orange', 'green', 'red', 'purple']
    color_map = {take: color for take, color in zip(TAKE_FOLDERS, color_list)}

    y_positions = {label: i for i, label in enumerate(top_labels)}
    offsets = np.linspace(-0.3, 0.3, len(TAKE_FOLDERS))
    bar_height = 0.6 / len(TAKE_FOLDERS)

    for i, take in enumerate(TAKE_FOLDERS):
        if take in all_plot_data:
            for label, intervals in all_plot_data[take].items():
                if label in y_positions:
                    y_pos = y_positions[label]
                    ax.broken_barh(intervals, (y_pos + offsets[i], bar_height), facecolors=color_map[take])

    legend_patches = [mpatches.Patch(color=color_map[take], label=take) for take in TAKE_FOLDERS]
    ax.legend(handles=legend_patches, bbox_to_anchor=(1.01, 1), loc='upper left')

    ax.set_yticks(range(len(top_labels)))
    ax.set_yticklabels(top_labels)
    ax.invert_yaxis()
    ax.set_xlabel("Time (ns)", fontsize=14)
    ax.set_ylabel("Hydrogen Bond", fontsize=14)
    ax.set_title(f"Binding Site H-Bond Timelines - {ff_name}", fontsize=16, fontweight='bold')
    ax.grid(axis='x', linestyle='--', alpha=0.6)

    fig.tight_layout(rect=[0, 0, 0.9, 1])

    output_file = f"bindingsite_hbond_timeline_{ff_name}.png"
    plt.savefig(output_file, dpi=600)
    print(f"Plot saved to '{output_file}'")
    plt.show()


def run_analysis_for_ff(config, site_resids, global_top_labels):
    """
    Executes the data collection and plotting for a single force field.
    """
    ff_name = config['name']
    print(f"\n{'=' * 70}\n--- Second Pass: Collecting Data for {ff_name} ---\n{'=' * 70}")

    # CORRECTED: Look up chain ID for this specific FF
    yaml_path = os.path.join(config['base_dir'], "protein_names.yaml")
    chain_id = get_chain_id_for_protein(yaml_path, PROTEIN_OF_INTEREST)
    if not chain_id:
        print(f"Warning: Could not find chain ID for {config['name']}. Skipping plot generation.")
        return

    all_plot_data = {}
    for take in TAKE_FOLDERS:
        pdb_path = os.path.join(config['base_dir'], take, config['pdb'])
        xtc_path = os.path.join(config['base_dir'], take, config['xtc'])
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
            label = get_bond_label(u, int(bond[1]), int(bond[3]))
            if label in global_top_labels:
                donor_atom = u.atoms[int(bond[1])]
                acceptor_atom = u.atoms[int(bond[3])]
                if donor_atom.resid in site_resids and acceptor_atom.resid in site_resids:
                    records.append({'frame': bond[0], 'label': label})

        take_plot_data = {}
        if records:
            df = pd.DataFrame(records)
            time_ns = u.trajectory.dt / 1000.0
            for label in global_top_labels:
                bond_frames = df[df['label'] == label]['frame'].values
                if len(bond_frames) > 0:
                    blocks = find_continuous_blocks(bond_frames)
                    intervals = [(s * time_ns, (e - s + 1) * time_ns) for s, e in blocks]
                    take_plot_data[label] = intervals
        all_plot_data[take] = take_plot_data

    if all_plot_data:
        plot_combined_timelines(all_plot_data, global_top_labels, ff_name)


if __name__ == "__main__":
    site_resids = define_binding_site_resids(
        REF_TOPOLOGY_PATH, REF_XTC_PATH, LIGAND_SELECTION, BINDING_SITE_CUTOFF_A, RESIDUE_ID_OFFSET
    )
    if not site_resids:
        print("Aborting: failed to define binding site.")
    else:
        # Run global analysis to get a single, consistent list of top bonds
        global_top_labels = get_global_top_bonds(FF_CONFIGS, site_resids, TOP_N_BONDS_TO_PLOT)

        if not global_top_labels:
            print("Aborting: No H-bonds found in global analysis.")
        else:
            # Loop through each FF to collect data and plot
            for ff_config in FF_CONFIGS:
                run_analysis_for_ff(ff_config, site_resids, global_top_labels)

    print("\n--- All Analyses Complete ---")