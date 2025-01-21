from Bio.PDB import PDBParser

def get_protein_ranges(pdb_file):
    parser = PDBParser()
    structure = parser.get_structure("protein", pdb_file)

    protein_ranges = {}
    for model in structure:
        for chain in model:
            chain_id = chain.get_id()
            if chain_id.isalnum() and 'A' <= chain_id <= 'Z':
                atoms = list(chain.get_atoms())
                if atoms:
                    first_atom_index = atoms[0].get_serial_number()
                    last_atom_index = atoms[-1].get_serial_number()
                    protein_ranges[chain_id] = (first_atom_index, last_atom_index)

    return protein_ranges

if __name__ == "__main__":
    pdb_file = "md_0_1Mu.pdb"
    ranges = get_protein_ranges(pdb_file)
    for chain_id, (start, end) in ranges.items():
        print(f"Chain {chain_id}: First Index = {start}, Last Index = {end}")
