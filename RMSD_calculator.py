import MDAnalysis as mda
from MDAnalysis.analysis import rms
import os
import glob
import dssp_to_index_file

def pdb_file_from_xtc_name(file_path):
    # Split the input path into directory and filename
    dir_name, _ = os.path.split(file_path)
    # Create the search pattern for PDB files in the same directory
    pdb_pattern = os.path.join(dir_name, '*.pdb')
    # Use glob to find PDB files matching the pattern
    pdb_files = glob.glob(pdb_pattern)
    # Check if any PDB files are found
    if not pdb_files:
        # Raise an exception if no PDB file is found
        raise FileNotFoundError(f"No matching PDB file found in {dir_name}")
    # Return the path of the first PDB file found
    return os.path.abspath(pdb_files[0])

def calulate_number_proteins_by_chains(u, xtc_file):
    try:
        chain_ids = set(atom.chainID for atom in u.atoms)
        # Count the number of unique chain IDs
        number_proteins = len(chain_ids)
        print(f"Detected {number_proteins} proteins in your trajectory.")
    except Exception as e:
        print(f"Error processing file {xtc_file} for number proteins (will assume 1 protein instead): {e}")
        number_proteins = 1
    return number_proteins


def calculate_RMSD(xtc_file):
    # Save the current directory
    current_dir = os.getcwd()
    try:
        # Set the current working directory to the directory of the input XTC file
        os.chdir(os.path.dirname(xtc_file))
        pdb_file = pdb_file_from_xtc_name(xtc_file)
        # Create a Universe object from the PDB file
        u = mda.Universe(pdb_file, xtc_file)
        # Calculate the number of proteins in your pdb/xtc by chain number
        number_proteins = calulate_number_proteins_by_chains(u, xtc_file)

        # Create a directory to store the RMSD results
        if not os.path.exists('rmsd_results'):
            os.mkdir('rmsd_results')

        # Create a list to store RMSD values for each protein
        rmsd_values = [[] for _ in range(number_proteins)]

        # Iterate through each protein chain
        for protein_index in range(number_proteins):
            # Select atoms belonging to the current protein chain
            chain_id = chr(protein_index + 65)  # Convert index to character ('A' for 0, 'B' for 1, and so on)
            protein_atoms = u.select_atoms(f"chainID {chain_id} and (backbone or name BB)")

            # Get the reference frame positions (first frame) for the current protein
            u.trajectory[0]

            # Save the reference frame positions to a file
            reference_structure_file = os.path.join(os.path.dirname(xtc_file), "rmsd_results/", f"rmsd_reference_structure_{chain_id}.pdb")
            with mda.Writer(reference_structure_file, protein_atoms.n_atoms) as W:
                W.write(protein_atoms)

            # Load the saved reference structure from the PDB file
            ref_structure = mda.Universe(reference_structure_file)

            # Iterate through frames in the trajectory
            for ts in u.trajectory:
                # Calculate the RMSD using the loaded reference structure for the current protein
                rmsd = rms.rmsd(protein_atoms.positions, ref_structure.select_atoms(f"chainID {chain_id} and (backbone or name BB)").positions,
                                center=True, superposition=True)
                rmsd_values[protein_index].append(rmsd)

            # Save the RMSD values to a file for the current protein
            output_file = (f'rmsd_results/{chain_id}_rmsd.dat')
            absolute_dir_output_file = os.path.join(os.path.dirname(xtc_file), f'rmsd_results/{chain_id}_rmsd.dat')
            with open(output_file, 'w') as f:
                for rmsd in rmsd_values[protein_index]:
                    f.write(f'{rmsd}\n')

            print(f"RMSD calculation for protein {chain_id} using the loaded reference structure completed and results saved in {absolute_dir_output_file}")
        print("RMSD calculation for all proteins completed.")
    finally:
        # Change back to the original directory
        os.chdir(current_dir)

def calculate_RMSD_by_resid(xtc_file, chain_id, residue_selection, alpha_beta_rest="alpha"):
    # Save the current directory
    current_dir = os.getcwd()
    try:
        # Set the current working directory to the directory of the input XTC file
        os.chdir(os.path.dirname(xtc_file))
        pdb_file = pdb_file_from_xtc_name(xtc_file)
        # Create a Universe object from the PDB file
        u = mda.Universe(pdb_file, xtc_file)
        # Calculate the number of proteins in your pdb/xtc by chain number
        number_proteins = calulate_number_proteins_by_chains(u, xtc_file)

        # Create a directory to store the RMSD results
        if not os.path.exists('rmsd_results'):
            os.mkdir('rmsd_results')

        # Create a list to store RMSD values for each protein
        rmsd_values = [[] for _ in range(number_proteins)]

        # Iterate through each protein chain
        # for protein_index in range(number_proteins):
        protein_index = 0
        # Select atoms belonging to the current protein chain
        # chain_id = chr(protein_index + 65)  # Convert index to character ('A' for 0, 'B' for 1, and so on)
        protein_atoms = u.select_atoms(f"chainID {chain_id} and (backbone or name BB) and ({residue_selection})")

        # Get the reference frame positions (first frame) for the current protein
        u.trajectory[0]

        # Save the reference frame positions to a file
        reference_structure_file = os.path.join(os.path.dirname(xtc_file), "rmsd_results/", f"rmsd_reference_structure_{chain_id}_{alpha_beta_rest}.pdb")
        with mda.Writer(reference_structure_file, protein_atoms.n_atoms) as W:
            W.write(protein_atoms)

        # Load the saved reference structure from the PDB file
        ref_structure = mda.Universe(reference_structure_file)

        # Iterate through frames in the trajectory
        for ts in u.trajectory:
            # Calculate the RMSD using the loaded reference structure for the current protein
            rmsd = rms.rmsd(protein_atoms.positions, ref_structure.select_atoms(f"chainID {chain_id} and (backbone or name BB) and ({residue_selection})").positions,
                            center=True, superposition=True)
            rmsd_values[protein_index].append(rmsd)

        # Save the RMSD values to a file for the current protein
        output_file = (f'rmsd_results/{chain_id}_rmsd_{alpha_beta_rest}.dat')
        absolute_dir_output_file = os.path.join(os.path.dirname(xtc_file), f'rmsd_results/{chain_id}_rmsd_{alpha_beta_rest}.dat')
        with open(output_file, 'w') as f:
            for rmsd in rmsd_values[protein_index]:
                f.write(f'{rmsd}\n')

        print(f"RMSD ({alpha_beta_rest}) calculation for protein {chain_id} using the loaded reference structure completed and results saved in {absolute_dir_output_file}")
        print("RMSD calculation for all proteins completed.")
    finally:
        # Change back to the original directory
        os.chdir(current_dir)


def print_resid_forMDA_ignore(xtc_file, chain_id, residue_selection, alpha_beta_rest="alpha"):
    # Save the current directory
    current_dir = os.getcwd()
    try:
        # Set the current working directory to the directory of the input XTC file
        os.chdir(os.path.dirname(xtc_file))
        pdb_file = pdb_file_from_xtc_name(xtc_file)
        # Create a Universe object from the PDB file
        u = mda.Universe(pdb_file, xtc_file)
        # Calculate the number of proteins in your pdb/xtc by chain number
        number_proteins = calulate_number_proteins_by_chains(u, xtc_file)

        # Create a directory to store the RMSD results
        if not os.path.exists('rmsd_results'):
            os.mkdir('rmsd_results')

        # Create a list to store RMSD values for each protein
        rmsd_values = [[] for _ in range(number_proteins)]

        # Iterate through each protein chain
        # for protein_index in range(number_proteins):
        protein_index = 0
        # Select atoms belonging to the current protein chain
        # chain_id = chr(protein_index + 65)  # Convert index to character ('A' for 0, 'B' for 1, and so on)
        protein_atoms = u.select_atoms(f"chainID {chain_id}")

        # Get the reference frame positions (first frame) for the current protein
        u.trajectory[0]

        # Get the unique residues (residues)
        unique_residues = protein_atoms.residues
        print(f"chain {chain_id}")
        # Print the residue IDs
        for residue in unique_residues:
            print(residue.resid)
        print("done printing")
    finally:
        # Change back to the original directory
        os.chdir(current_dir)


# Example usage:
if __name__ == "__main__":
    # input_xtc_file = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_1/md_noWater_PBC_unwrapped_1000FRAMES.xtc"
    # calculate_RMSD(input_xtc_file)

    for i in range(1,6):
        input_xtc_file = f"/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_{i}/md_noWater_PBC_unwrapped_1000FRAMES.xtc"

        ### Proper Script for 3 proteins complete
        # for protein_letter, protein_name in zip(("A", "B", "H"), ("SpeA", "FkpA", "RbsB")):
        #     dssp_file = f"/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_{i}/DSSP_results/{protein_name}_dssp.dat"  #did AMBER_1 for CG systens {i}
        #     alpha, beta, rest = dssp_to_index_file.dssp_to_index(dssp_file, CoarseGrain = False)   #CoarseGrain=True to NOT shift resid like for AA sims
        #     for structural, structure_type in zip((alpha, beta, rest), ("alpha", "beta", "rest")):
        #         calculate_RMSD_by_resid(input_xtc_file, chain_id=protein_letter, residue_selection=structural, alpha_beta_rest=structure_type)

        ### Only hand-picked resid for hand-picked protein FkpA
        # dssp_file = f"/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_{i}/DSSP_results/FkpA_dssp.dat"  # did AMBER_1 for CG systens {i}
        # # resid 44:70 or resid 76:86 or (resid 95:103 or resid 105:137) or resid 200:206"
        # calculate_RMSD_by_resid(input_xtc_file, chain_id="B", residue_selection="resid 200:206",
        #                             alpha_beta_rest="alpha_200_206")
