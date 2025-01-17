import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.Polypeptide import is_aa

# Define the ranges for domain 1 and domain 2
DOMAIN_1 = list(range(1, 104)) + list(range(236, 265))
DOMAIN_2 = list(range(104, 236)) + list(range(265, 272))

def get_domain_atoms(structure, domain):
    """
    Get the alpha-carbon atoms of a specific domain from a structure.
    """
    atoms = []
    first_residue_printed = False  # Ensure we only print the first residue once
    for model in structure:
        for chain in model:
            for residue in chain:
                # Print the first residue number and name for sanity check
                if not first_residue_printed:
                    print(f"First residue in chain {chain.id}: {residue.resname} {residue.id[1]}")
                    first_residue_printed = True

                # Filter residues by their number and ensure they're amino acids
                if residue.id[1] in domain and is_aa(residue):
                    atoms.append(residue['CA'])
    return atoms


def calculate_center_of_mass(atoms):
    """
    Calculate the center of mass of a set of atoms.
    """
    coords = np.array([atom.coord for atom in atoms])
    return coords.mean(axis=0)


def main(pdb_file_1, pdb_file_2):
    # Parse the PDB files
    parser = PDBParser(QUIET=True)
    structure_1 = parser.get_structure('protein_1', pdb_file_1)
    structure_2 = parser.get_structure('protein_2', pdb_file_2)

    # Get the alpha-carbon atoms for domain 1 and domain 2
    atoms_domain_1_1 = get_domain_atoms(structure_1, DOMAIN_1)
    atoms_domain_1_2 = get_domain_atoms(structure_2, DOMAIN_1)

    atoms_domain_2_1 = get_domain_atoms(structure_1, DOMAIN_2)
    atoms_domain_2_2 = get_domain_atoms(structure_2, DOMAIN_2)

    # Print the sizes of the atom lists
    print(f"Number of atoms in domain 1 of structure 1: {len(atoms_domain_1_1)}")
    print(f"Number of atoms in domain 1 of structure 2: {len(atoms_domain_1_2)}")
    print(f"Number of atoms in domain 2 of structure 1: {len(atoms_domain_2_1)}")
    print(f"Number of atoms in domain 2 of structure 2: {len(atoms_domain_2_2)}")

    # Check if the sizes match before attempting alignment
    if len(atoms_domain_1_1) != len(atoms_domain_1_2):
        print("Error: Atom lists for domain 1 are of different sizes. Alignment cannot be performed.")
        return

    # Align domain 1 of both structures
    super_imposer = Superimposer()
    super_imposer.set_atoms(atoms_domain_1_1, atoms_domain_1_2)
    super_imposer.apply(structure_2.get_atoms())

    # Calculate the center of mass for domain 2 of both structures
    com_domain_2_1 = calculate_center_of_mass(atoms_domain_2_1)
    com_domain_2_2 = calculate_center_of_mass(atoms_domain_2_2)

    # Calculate the difference in center of mass between the two domain 2s
    diff_com = np.linalg.norm(com_domain_2_1 - com_domain_2_2)

    print(f"Difference in center of mass between domain 2 of the two structures: {diff_com:.3f} Å")


def extract_ca_and_save(input_pdb_file, output_pdb_file):
    """
    Extracts all CA lines from the input PDB file, renumbers residues to start at 1, and saves them to a new PDB file.

    Parameters:
    - input_pdb_file: Path to the input PDB file.
    - output_pdb_file: Path to the output PDB file.
    """
    residue_number = 1
    with open(input_pdb_file, 'r') as infile, open(output_pdb_file, 'w') as outfile:
        for line in infile:
            if line.startswith("ATOM") and line[13:15] == "CA":
                # Modify residue number in the line
                new_line = line[:22] + f"{residue_number:4d}" + line[26:]
                outfile.write(new_line)
                residue_number += 1

if __name__ == "__main__":
    input_pdb_file = "1urp_AF-P02925-F1-model_v4_originalRbsB.pdb"  # Path to the input PDB file
    output_pdb_file = "1urp_AF-P02925-F1-model_v4_originalRbsB_CAonly.pdb"  # Path to the output PDB file
    # extract_ca_and_save(input_pdb_file, output_pdb_file)
# needs to change HID and HSD to HIS also in gromacs files compared to 2dri (by hand)

    pdb_file_1 = "2dri_CAonly.pdb"  # Path to first PDB file
    pdb_file_2 = "1ba2_molA.pdb"  # Path to second PDB file

    main(pdb_file_1, pdb_file_2)






