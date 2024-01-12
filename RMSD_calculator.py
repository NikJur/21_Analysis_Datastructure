import MDAnalysis as mda
from MDAnalysis.analysis import rms
import os
import glob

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
                rmsd = rms.rmsd(protein_atoms.positions, ref_structure.select_atoms(f"chainID {chain_id}").positions,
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


# Example usage:
if __name__ == "__main__":
    input_xtc_file = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5/md_0_1Mu_noWater_PBCunwrapped.xtc"
    calculate_RMSD(input_xtc_file)