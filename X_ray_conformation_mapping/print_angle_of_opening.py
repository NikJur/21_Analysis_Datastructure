import os
from Bio.PDB import PDBParser
import numpy as np

def calculate_angle(structure, atom1_info, atom2_info, atom3_info):
    """
    Calculates the angle between three atoms in a structure.

    :param structure: Bio.PDB structure object.
    :param atom1_info: Tuple in the form of (residue_name, residue_id, atom_name)
    :param atom2_info: Tuple in the form of (residue_name, residue_id, atom_name)
    :param atom3_info: Tuple in the form of (residue_name, residue_id, atom_name)
    :return: Angle in degrees.
    """
    # Extract atoms from the structure
    atom1 = get_atom(structure, *atom1_info)
    atom2 = get_atom(structure, *atom2_info)
    atom3 = get_atom(structure, *atom3_info)

    # Get coordinates of each atom
    coord1 = atom1.get_coord()
    coord2 = atom2.get_coord()
    coord3 = atom3.get_coord()

    # Calculate vectors
    vector1 = coord1 - coord2
    vector2 = coord3 - coord2

    # Calculate angle
    cos_theta = np.dot(vector1, vector2) / (np.linalg.norm(vector1) * np.linalg.norm(vector2))
    angle = np.degrees(np.arccos(cos_theta))

    return angle

def get_atom(structure, residue_name, residue_id, atom_name):
    """
    Retrieves an atom object from the structure.

    :param structure: Bio.PDB structure object.
    :param residue_name: Name of the residue (e.g., 'LEU').
    :param residue_id: ID of the residue (e.g., 37).
    :param atom_name: Name of the atom (e.g., 'CA').
    :return: Atom object.
    """
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.get_resname() == residue_name and residue.get_id()[1] == residue_id:
                    return residue[atom_name]
    raise ValueError(f"Atom {atom_name} in residue {residue_name}{residue_id} not found.")

def process_all_pdb_files(directory, primary_set, fallback_set):
    """
    Processes all PDB files in the given directory and calculates the angle for each.
    Tries the primary atom set first, and falls back to the alternative set if the primary fails.

    :param directory: Path to the directory containing PDB files.
    :param primary_set: Primary atom set as tuples of (residue_name, residue_id, atom_name)
    :param fallback_set: Fallback atom set as tuples of (residue_name, residue_id, atom_name)
    """
    pdb_parser = PDBParser(QUIET=True)

    for filename in os.listdir(directory):
        if filename.endswith(".pdb"):
            pdb_path = os.path.join(directory, filename)
            print(f"Processing file: {filename}")

            try:
                structure = pdb_parser.get_structure(filename, pdb_path)

                try:
                    # Try with the primary set
                    angle = calculate_angle(structure, *primary_set)
                    print(f"  Angle in {filename} (primary set): {angle:.2f} degrees")
                    print(f"The angle between {filename} and 2DRI (ie. closed) is {angle - 66.44:.2f} degrees.")
                except ValueError:
                    # If the primary set is not found, try the fallback set
                    print("  Primary set not found, trying fallback set...")
                    angle = calculate_angle(structure, *fallback_set)
                    print(f"  Angle in {filename} (fallback set): {angle:.2f} degrees")
                    print(f"The angle between {filename} and 2DRI (ie. closed) is {angle - 66.44:.2f} degrees.")

            except Exception as e:
                print(f"  Error processing {filename}: {e}")

if __name__ == "__main__":
    directory = "./"  # Replace with your folder path containing PDB files

    # Define primary atom set (residue name, residue ID, atom name)
    primary_set = [
        ("LEU", 37, "CA"),
        ("ASP", 264, "CA"),
        ("GLN", 160, "CA")
    ]

    # Define fallback atom set (residue name, residue ID, atom name)
    #Numbering in AF based structures is shifted by 25
    fallback_set = [
        ("LEU", 62, "CA"),
        ("ASP", 289, "CA"),
        ("GLN", 185, "CA")
    ]

    # Process all PDB files in the directory
    process_all_pdb_files(directory, primary_set, fallback_set)