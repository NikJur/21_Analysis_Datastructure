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
    calculate their SASA, print the results in a table, and find
    the protein with the SASA closest to a reference protein (GFP).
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

    # A dictionary to store the results: {filename: sasa_value_in_A2}
    sasa_results = {}

    # Loop through each found PDB file.
    for pdb_file in pdb_files:
        full_path = os.path.join(folder_path, pdb_file)
        sasa_value_A2 = calculate_sasa_for_pdb(full_path)

        # Only add to results if calculation was successful.
        if sasa_value_A2 is not None:
            sasa_results[pdb_file] = sasa_value_A2

    # Print the results in a neatly formatted table.
    print("--- SASA Calculation Results ---")
    print(f"{'PDB File':<30} | {'SASA (nm²)'}")
    print("-" * 45)

    # Sort the results by filename for consistent output.
    for filename, sasa_A2 in sorted(sasa_results.items()):
        # Convert SASA from square angstroms (Å²) to square nanometers (nm²).
        # 1 Å² = 0.01 nm²
        sasa_nm2 = sasa_A2 * 0.01

        # Format the output string for alignment.
        print(f"{filename:<30} | {sasa_nm2:>12.2f}")
    print("-" * 45)

    # --- Find the protein with SASA closest to GFP ---
    gfp_pdb_filename = '2qle.pdb'

    # Ensure the reference GFP file was found and processed
    if gfp_pdb_filename not in sasa_results:
        print(f"\nReference file '{gfp_pdb_filename}' not found. Cannot determine the closest protein.")
        return

    # Get the SASA value for GFP (2qle.pdb) in Å²
    gfp_sasa_A2 = sasa_results[gfp_pdb_filename]

    # Variables to track the closest match
    closest_protein_filename = None
    min_difference_A2 = float('inf')  # Initialize with a very large number

    # Find the protein with the SASA value closest to GFP's
    for filename, sasa_A2 in sasa_results.items():
        # Skip comparing the GFP file to itself
        if filename == gfp_pdb_filename:
            continue

        # Calculate the absolute difference in SASA
        difference_A2 = abs(sasa_A2 - gfp_sasa_A2)

        # If this is the smallest difference found so far, update our records
        if difference_A2 < min_difference_A2:
            min_difference_A2 = difference_A2
            closest_protein_filename = filename

    # Print the final result about the closest protein
    if closest_protein_filename:
        # Get the SASA of the closest protein
        closest_sasa_A2 = sasa_results[closest_protein_filename]

        # Convert values to nm² for the final print statement
        gfp_sasa_nm2 = gfp_sasa_A2 * 0.01
        closest_sasa_nm2 = closest_sasa_A2 * 0.01
        min_diff_nm2 = min_difference_A2 * 0.01

        print(f"\nClosest protein to {gfp_pdb_filename} (SASA: {gfp_sasa_nm2:.2f} nm²):")
        print(f"-> {closest_protein_filename} (SASA: {closest_sasa_nm2:.2f} nm², Difference: {min_diff_nm2:.2f} nm²)")
    else:
        print("\nNo other proteins found to compare against.")


# This standard Python construct ensures that the main() function is called
# only when the script is executed directly (not when imported as a module).
if __name__ == "__main__":
    main()
