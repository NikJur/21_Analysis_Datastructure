import MDAnalysis as mda
from MDAnalysis.analysis import distances
import numpy as np
import os
import yaml  # Used for loading the protein names YAML file

# --- Main Configuration ---

# Base path for analysis directories
analysis_base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure"

# Define the force field directories to process
force_field_configs = {
    "AMBER": {
        "path": os.path.join(analysis_base_dir, "20_AMBER"),
        "pdb_name": "md_0_1002ns.pdb"
    },
    "AA": {
        "path": os.path.join(analysis_base_dir, "12_AA/1_monomer"),
        "pdb_name": "md_0_1002ns.pdb"
    },
    "SIRAH": {
        "path": os.path.join(analysis_base_dir, "13_SIRAH"),
        "pdb_name": "md_0_1Mu.pdb"  # SIRAH uses a different PDB name
    }
}

# Define the simulation runs to analyze within each force field directory
take_folders = [f"Take_{i}" for i in range(1, 6)]

# Target chain ID for the analysis
target_chain_id = "H"

# Output file to store all results
output_file_path = os.path.join(analysis_base_dir, "closest_interaction_results.txt")


# --- Analysis Function ---

def find_closest_protein_contact(pdb_path, xtc_path, target_chain, protein_names):
    """
    Analyzes a single trajectory to find the minimum distance between a target
    protein chain and all other protein chains.

    Args:
        pdb_path (str): Path to the PDB structure/topology file.
        xtc_path (str): Path to the XTC trajectory file.
        target_chain (str): The chain ID of the protein of interest.
        protein_names (dict): Mapping from chain ID to protein name.

    Returns:
        A dictionary with the results, or None if an error occurs.
    """
    # Check if input files exist before trying to load
    if not os.path.exists(pdb_path) or not os.path.exists(xtc_path):
        print(f"  - Skipping: PDB or XTC not found at:\n    PDB: {pdb_path}\n    XTC: {xtc_path}")
        return None

    try:
        universe = mda.Universe(pdb_path, xtc_path)
    except Exception as e:
        print(f"  - Skipping: Error loading files with MDAnalysis: {e}")
        return None

    target_protein = universe.select_atoms(f"segid {target_chain} and protein")
    if len(target_protein) == 0:
        print(f"  - Skipping: Could not find target chain '{target_chain}' in {pdb_path}.")
        return None

    all_chain_ids = [seg.segid for seg in universe.segments]
    other_chain_ids = [cid for cid in all_chain_ids if cid != target_chain]

    other_proteins = {
        chain_id: universe.select_atoms(f"segid {chain_id} and protein")
        for chain_id in other_chain_ids
    }

    overall_min_dist = float('inf')
    closest_chain = None
    closest_frame = -1

    # Iterate through each frame in the trajectory
    for ts in universe.trajectory:
        box_dimensions = ts.dimensions
        for chain_id, protein_group in other_proteins.items():
            dist_array = distances.distance_array(
                target_protein.positions,
                protein_group.positions,
                box=box_dimensions
            )
            current_dist = np.min(dist_array)

            if current_dist < overall_min_dist:
                overall_min_dist = current_dist
                closest_chain = chain_id
                closest_frame = ts.frame

    if closest_chain:
        return {
            "target_protein_name": protein_names.get(target_chain, "N/A"),
            "min_distance": f"{overall_min_dist:.4f}",
            "closest_chain_id": closest_chain,
            "closest_protein_name": protein_names.get(closest_chain, "N/A"),
            "frame": closest_frame
        }
    return None


# --- Main Execution ---

def main():
    """
    Main function to orchestrate the analysis across all specified
    directories and save the results.
    """
    all_results = []

    print("--- Starting Full Analysis ---")

    # Loop over each defined force field
    for ff_name, config in force_field_configs.items():
        print(f"\nProcessing Force Field: {ff_name}")
        ff_path = config["path"]

        # Load the protein names for this force field
        yaml_path = os.path.join(ff_path, "protein_names.yaml")
        if not os.path.exists(yaml_path):
            print(f"  - WARNING: protein_names.yaml not found in {ff_path}. Skipping this force field.")
            continue

        with open(yaml_path, 'r') as f:
            protein_names = yaml.safe_load(f).get('chain_labels', {})

        # Loop over each "Take" folder
        for take_folder in take_folders:
            print(f"-> Analyzing: {take_folder}")

            # Define paths for the current simulation
            sim_dir = os.path.join(ff_path, take_folder)
            pdb_file = os.path.join(sim_dir, config["pdb_name"])
            xtc_file = os.path.join(sim_dir, "md_noWater_PBC_unwrapped_1000FRAMES.xtc")

            # Run the analysis
            result = find_closest_protein_contact(pdb_file, xtc_file, target_chain_id, protein_names)

            # Store the result if successful
            if result:
                result['force_field'] = ff_name
                result['take'] = take_folder
                all_results.append(result)
                print(f"  - Success: Closest is {result['closest_protein_name']} ({result['min_distance']} Å)")

    # Write all collected results to the output file
    print(f"\n--- Analysis Complete ---")
    print(f"Writing {len(all_results)} results to {output_file_path}")

    with open(output_file_path, 'w') as f:
        f.write("ForceField, Take, TargetProtein, Min_Distance_A, Closest_Protein, Frame\n")
        for res in all_results:
            f.write(
                f"{res['force_field']}, {res['take']}, {res['target_protein_name']}({target_chain_id}), "
                f"{res['min_distance']}, {res['closest_protein_name']}({res['closest_chain_id']}), {res['frame']}\n"
            )

    print("Done.")


if __name__ == "__main__":
    main()
