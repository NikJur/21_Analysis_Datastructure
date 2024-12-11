import MDAnalysis as mda
import numpy as np

def calculate_torsion_angle(ca1, ca2, ca3, ca4):
    """Calculate the torsion angle formed by four points (Cα atoms in this case)."""
    b1 = ca2.position - ca1.position
    b2 = ca3.position - ca2.position
    b3 = ca4.position - ca3.position

    # Normal vectors to the planes formed by b1, b2 and b2, b3
    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)

    # Normalize
    n1 /= np.linalg.norm(n1)
    n2 /= np.linalg.norm(n2)

    # Orthogonal vector to b2 in the plane of n1
    m1 = np.cross(n1, b2 / np.linalg.norm(b2))

    x = np.dot(n1, n2)
    y = np.dot(m1, n2)

    return abs(np.degrees(np.arctan2(y, x)))

def get_residue_ca(universe, res_id):
    """Get the Cα atom of a specified residue ID."""
    return universe.select_atoms(f"resid {res_id} and name CA").atoms[0]

def print_pdb_line(pdb_file, res_id):
    """Print the line corresponding to the Cα atom of the given residue ID in the PDB file for the case I want to check they are correct."""
    with open(pdb_file, 'r') as f:
        for line in f:
            if line.startswith("ATOM") and f"CA" in line[12:16] and f"{res_id}" in line[22:26].strip():
                print(line.strip())
                break

def calculate_absolute_torsion_angles(pdb_file):
    """Calculate the absolute torsion angles between specific residues in a PDB file."""
    universe = mda.Universe(pdb_file)

    # Define residue pairs
    residue_pairs = [
        (103, 104),
        (235, 236),
        (264, 265)
    ]

    # Calculate and print absolute torsion angles
    for res1, res2 in residue_pairs:
        # Select CA atoms for the required residues
        ca1 = get_residue_ca(universe, res1 - 1)  # Previous residue
        ca2 = get_residue_ca(universe, res1)
        ca3 = get_residue_ca(universe, res2)
        ca4 = get_residue_ca(universe, res2 + 1)  # Next residue

        # Print PDB lines for each CA atom
        print(f"\nResidues involved in torsion calculation between {res1} and {res2}:")
        print("Residue 1:")
        print_pdb_line(pdb_file, res1)
        print("Residue 2:")
        print_pdb_line(pdb_file, res2)

        # Calculate torsion angle
        angle = calculate_torsion_angle(ca1, ca2, ca3, ca4)
        print(f"Absolute torsion angle between residues {res1} and {res2}: {angle:.2f} degrees")

# Example usage
pdb_file = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/X_ray_conformation_mapping/1ba2_molA.pdb"
calculate_absolute_torsion_angles(pdb_file)
