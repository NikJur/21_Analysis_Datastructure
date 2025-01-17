import os
import MDAnalysis as mda
from MDAnalysis.analysis.rms import rmsd

def load_pdb_files(folder_path):
    """Load all PDB files from a given folder."""
    pdb_files = [f for f in os.listdir(folder_path) if f.endswith('.pdb')]
    return pdb_files

def calculate_rmsd_backbone(pdb_file1, pdb_file2, folder_path):
    """Calculate the RMSD between two PDB structures using backbone atoms only."""
    # Load PDB files using MDAnalysis
    u1 = mda.Universe(os.path.join(folder_path, pdb_file1))
    u2 = mda.Universe(os.path.join(folder_path, pdb_file2))

    # Select backbone atoms from each structure
    backbone1 = u1.select_atoms("name CA" or "name N" or "name C")
    backbone2 = u2.select_atoms("name CA" or "name BB" or "name C")

    if len(backbone1) != len(backbone2):
        print(f"Different number of backbone atoms between {pdb_file1} and {pdb_file2}:")
        print(f"{pdb_file1} has {len(backbone1)} backbone atoms.")
        print(f"{pdb_file2} has {len(backbone2)} backbone atoms.")
        return None  # Skip RMSD calculation if atom numbers are different

    # Calculate RMSD
    rmsd_value = rmsd(backbone1.positions, backbone2.positions)
    return rmsd_value

def main(folder_path):
    pdb_files = load_pdb_files(folder_path)

    for i, pdb_file1 in enumerate(pdb_files):
        for j, pdb_file2 in enumerate(pdb_files):
            if i >= j:
                continue  # Avoid redundant calculations

            # Calculate RMSD using backbone atoms
            try:
                rmsd_value = calculate_rmsd_backbone(pdb_file1, pdb_file2, folder_path)
                if rmsd_value is not None:
                    print(f"RMSD between {pdb_file1} and {pdb_file2} (backbone only): {rmsd_value:.4f}")
            except Exception as e:
                print(f"Failed to calculate RMSD for {pdb_file1} and {pdb_file2}: {str(e)}")


if __name__ == "__main__":
    folder_path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/X_ray_conformation_mapping/"
    main(folder_path)