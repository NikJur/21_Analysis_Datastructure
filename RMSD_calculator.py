import MDAnalysis as mda
from MDAnalysis.analysis import rms
from MDAnalysis.transformations import unwrap
import os

# Load the trajectory and topology files
pdb_file = "md_0_1Mu2ns_Protein_whole_time0.pdb"
xtc_file = "md_0_1Mu2ns_Protein_whole.xtc"

# Create a Universe object from the PDB file
u = mda.Universe(pdb_file, xtc_file)

# Create a directory to store the RMSD results
if not os.path.exists('rmsd_results'):
    os.mkdir('rmsd_results')

# Create a list to store RMSD values for each protein
rmsd_values = [[] for _ in range(13)]

# Iterate through each protein chain
for protein_index in range(13):
    # Select atoms belonging to the current protein chain
    chain_id = chr(protein_index + 65)  # Convert index to character ('A' for 0, 'B' for 1, and so on)
    protein_atoms = u.select_atoms(f"chainID {chain_id}")

    # Get the reference frame positions (first frame) for the current protein
    u.trajectory[0]
    ref_frame_positions = protein_atoms.positions.copy()

    # Save the reference frame positions to a file
    reference_structure_file = f"rmsd_reference_structure_{chain_id}.pdb"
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
    output_file = f'rmsd_results/{chain_id}_rmsd.dat'
    with open(output_file, 'w') as f:
        for rmsd in rmsd_values[protein_index]:
            f.write(f'{rmsd}\n')

    print(
        f"RMSD calculation for protein {chain_id} using the loaded reference structure completed and results saved in {output_file}")

print("RMSD calculation for all proteins completed.")