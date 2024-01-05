import os
import MDAnalysis as mda
from MDAnalysis.analysis import rms, align
import RMSD_calculator
import RMSF_visualizer
import numpy as np

def calculate_RMSF(xtc_file):
    # Save the current directory
    current_dir = os.getcwd()
    try:
        # Set the current working directory to the directory of the input XTC file
        os.chdir(os.path.dirname(xtc_file))
        pdb_file = RMSD_calculator.pdb_file_from_xtc_name(xtc_file)
        # Create a Universe object from the PDB file
        u = mda.Universe(pdb_file, xtc_file)
        # Calculate the number of proteins in your pdb/xtc by chain number
        number_proteins = RMSD_calculator.calulate_number_proteins_by_chains(u, xtc_file)

        # Create a directory to store the RMSF results
        if not os.path.exists('rmsf_results'):
            os.mkdir('rmsf_results')

        # Iterate through each protein chain
        for protein_index in range(number_proteins):
            # Select atoms belonging to the current protein chain
            chain_id = chr(protein_index + 65)  # Convert index to character ('A' for 0, 'B' for 1, and so on)

            # align structure and average for RMSF
            average = align.AverageStructure(u, u, select=f"chainID {chain_id} and (backbone or name BB)",
                                             ref_frame=0).run()
            ref = average.results.universe
            # Align trajectory
            aligner = align.AlignTraj(u, ref, select=f"chainID {chain_id} and (backbone or name BB)", in_memory=True).run()

            # Calculate RMSF
            protein_atoms = u.select_atoms(f"chainID {chain_id} and (backbone or name BB)")
            R = rms.RMSF(protein_atoms).run()

            # Save the RMSF values to a file for the current protein
            output_file = (f'rmsf_results/{chain_id}_rmsf.dat')
            absolute_dir_output_file = os.path.join(os.path.dirname(xtc_file), f'rmsf_results/{chain_id}_rmsf.dat')
            np.savetxt(output_file, np.column_stack((protein_atoms.resids, R.results.rmsf)), fmt='%d %.8f', header='Residue_number RMSF')

            print(f"RMSF calculation for protein {chain_id} completed and results saved in {absolute_dir_output_file}")

        print("RMSF calculation for all proteins completed.")
    finally:
        # Change back to the original directory
        os.chdir(current_dir)

def convert_rmsf_value_to_Bfactor_value(rmsf_number):
    Bfactor_number = ((8*(np.pi**2))/3)*(rmsf_number**2)
    return Bfactor_number


def calculate_b_factor(root_path, results_folder="rmsf_results"):
    subdirectories = RMSF_visualizer.find_subdirectories(path = root_path, target_name=results_folder, exclude_path=os.path.join(root_path, "plots"))
    for subdirectory in subdirectories:
        chain_labels = RMSF_visualizer.read_protein_names(subdirectory, results_folder)
        # Generate the corresponding rmsd_folder path
        rmsd_folder = os.path.join(os.path.dirname(subdirectory), "rmsd_results")
        try:
            # Check if rmsd_folder exists
            if os.path.exists(rmsd_folder):
                # List absolute paths of PDB files in the rmsd_folder
                pdb_files = [os.path.join(rmsd_folder, file) for file in os.listdir(rmsd_folder) if
                             file.endswith(".pdb")]
                for pdb_file in pdb_files:
                    # Load RMSF values from the file
                    pdb_file_name = os.path.basename(pdb_file)
                    chain_name_part = pdb_file_name[len("rmsd_reference_structure_"):-len(".pdb")]
                    rmsf_dat_file_path = os.path.join(subdirectory, f"{chain_name_part}_rmsf.dat")
                    data = np.loadtxt(rmsf_dat_file_path)
                    residue_numbers = data[:, 0]
                    rmsf_values = data[:, 1]

                    u = mda.Universe(pdb_file)

                    ## B-factor calculations:
                    u.add_TopologyAttr('tempfactors')  # add empty attribute for all atoms
                    protein = u.select_atoms('protein')  # select protein atoms

                    for residue, r_value in zip(protein.residues, rmsf_values):
                        residue.atoms.tempfactors = convert_rmsf_value_to_Bfactor_value(r_value)

                    # Use the chain_name_part to get the protein name from chain_labels dictionary
                    protein_name = f'{chain_labels["chain_labels"].get(chain_name_part, chain_name_part)}'

                    # Create new filename for rmsf-b-factor pdb
                    new_final_pdb_name = (f"{protein_name}_{chain_name_part}_rmsf_bfactor.pdb")

                    current_dir = os.getcwd()   # get current working dir
                    os.chdir(subdirectory) # set current working dir to rmsf_folder
                    u.atoms.write(new_final_pdb_name)
                    os.chdir(current_dir)   # change working dir back
                    print("Saved RMSF_B-factor to:", pdb_file)
                print("Completed all proteins for:", subdirectory)

            else:
                raise FileNotFoundError(
                    f"rmsd_folder was not found for {subdirectory}. RMSD analysis needs to be run first.")
        except FileNotFoundError as e:
            print(e)
            # Skip the current iteration and continue with the next subdirectory
            continue


# Example usage:
if __name__ == "__main__":
    input_xtc_file = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5/md_0_1Mu_noWater_PBCunwrapped.xtc"
    #calculate_RMSF(input_xtc_file)

    root_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5"
    calculate_b_factor(root_path)