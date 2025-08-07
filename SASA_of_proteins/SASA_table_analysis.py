import os
from Bio.PDB import PDBParser, SASA


def calculate_sasa_for_pdb(pdb_file_path):
    """
    Parses a PDB file and calculates its total Solvent Accessible Surface Area (SASA).

    This function uses the Shrake & Rupley algorithm, a numerical method that draws a
    sphere of a given radius (typically that of a water molecule) at multiple
    points around each atom and uses the number of these points that do not
    intersect with other atoms to determine the accessible surface area.

    Args:
        pdb_file_path (str): The full path to the input PDB file.

    Returns:
        float: The total SASA of the protein structure in square angstroms (Å²).
               Returns None if the file cannot be parsed or another error occurs.
    """
    # Initialize the PDB parser. QUIET=True suppresses warnings about
    # discontinuous chains or other common PDB format issues.
    parser = PDBParser(QUIET=True)

    try:
        # Get the structure object from the PDB file.
        # The first argument is an arbitrary ID for the structure.
        structure = parser.get_structure('protein_structure', pdb_file_path)

        # Initialize the ShrakeRupley SASA calculator.
        # You can specify parameters like the probe radius if needed,
        # but the defaults are generally suitable.
        sr = SASA.ShrakeRupley()

        # Compute the SASA. The level='S' parameter tells the calculator
        # to compute the SASA for the entire Structure object.
        # The result is attached directly to the structure object.
        sr.compute(structure, level='S')

        # The total SASA value is stored in the .sasa attribute of the top-level
        # structure object after computation.
        return structure.sasa

    except Exception as e:
        # Handle potential errors during file parsing or calculation.
        print(f"Could not process {os.path.basename(pdb_file_path)}: {e}")
        return None


def main():
    """
    Main function to find all PDB files in the current directory,
    calculate their SASA, and print the results in a table.
    """
    # Define the directory to search for PDB files.
    # '.' refers to the current directory where the script is running.
    folder_path = '.'
    print(f"Searching for PDB files in: {os.path.abspath(folder_path)}\n")

    # Use a list comprehension to find all files in the directory
    # that end with the '.pdb' extension.
    pdb_files = [f for f in os.listdir(folder_path) if f.lower().endswith('.pdb')]

    if not pdb_files:
        print("No PDB files found in this directory.")
        return

    # A dictionary to store the results: {filename: sasa_value}
    sasa_results = {}

    # Loop through each found PDB file.
    for pdb_file in pdb_files:
        full_path = os.path.join(folder_path, pdb_file)
        sasa_value = calculate_sasa_for_pdb(full_path)

        # Only add to results if calculation was successful.
        if sasa_value is not None:
            sasa_results[pdb_file] = sasa_value

    # Print the results in a neatly formatted table.
    print("--- SASA Calculation Results ---")
    print(f"{'PDB File':<25} | {'SASA (nm²)'}")
    print("-" * 40)

    # Sort the results by filename for consistent output.
    for filename, sasa in sorted(sasa_results.items()):
        # Convert SASA from square angstroms (Å²) to square nanometers (nm²).
        # 1 Å² = 0.01 nm²
        sasa_in_nm2 = sasa * 0.01

        # Format the output string for alignment.
        # :<25 aligns the text to the left within 25 characters.
        # :>12.2f aligns the number to the right within 12 characters,
        # with 2 decimal places.
        print(f"{filename:<25} | {sasa_in_nm2:>12.2f}")
    print("-" * 40)


# This standard Python construct ensures that the main() function is called
# only when the script is executed directly (not when imported as a module).
if __name__ == "__main__":
    main()
