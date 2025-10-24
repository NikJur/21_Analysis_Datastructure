# -*- coding: utf-8 -*-
"""
This script calculates the center of mass (COM) distance between two protein
chains (MalE and OpgG) from a series of PDB and XTC files located in different
simulation directories. It specifically analyzes the second frame of the
trajectory.
"""

import os
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array


def calculate_com_distance(pdb_file, xtc_file):
    """
    Analyzes a single trajectory frame to find the COM distance between two chains.

    This function loads a PDB/XTC structure, seeks to the second frame, corrects
    for periodic boundary conditions (PBC), creates selections for MalE (chain E)
    and OpgG (chain L), calculates the center of mass for each, and computes
    the Euclidean distance.

    Args:
        pdb_file (str): The absolute path to the input PDB topology file.
        xtc_file (str): The absolute path to the input XTC trajectory file.

    Returns:
        float: The distance between the centers of mass in Angstroms.
               Returns None if an error occurs or if chains are not found.
    """
    try:
        # Load the PDB topology and XTC trajectory into an MDAnalysis Universe.
        universe = mda.Universe(pdb_file, xtc_file)

        # Select the specific frame for analysis. Trajectory frames are zero-indexed,
        # so Frame 2 corresponds to index 1.
        universe.trajectory[1]

        # Create atom selections for the two proteins of interest.
        # 'chainid E' corresponds to the MalE protein.
        # 'chainid L' corresponds to the OpgG protein.
        male_protein = universe.select_atoms("protein and chainid E")
        opgg_protein = universe.select_atoms("protein and chainid L")

        # A check to ensure that both protein chains were actually found in the file.
        # If a selection is empty, we cannot proceed with the calculation.
        if len(male_protein) == 0:
            print(f"Warning: MalE (chain E) not found in {os.path.basename(pdb_file)}")
            return None
        if len(opgg_protein) == 0:
            print(f"Warning: OpgG (chain L) not found in {os.path.basename(pdb_file)}")
            return None

        # Before calculating COM, wrap all atoms to the primary unit cell.
        # This corrects for periodic boundary conditions (PBC), ensuring that
        # molecules are not artificially far apart if they've crossed a boundary.
        universe.atoms.wrap()

        # Calculate the center of mass for each protein. This returns a
        # 3D coordinate vector (x, y, z).
        male_com = male_protein.center_of_mass()
        opgg_com = opgg_protein.center_of_mass()

        # Get simulation box dimensions for distance calculation with PBC
        box_dimensions = universe.dimensions

        # Compute the distance using MDAnalysis's distance_array which can handle PBC.
        distance = distance_array(male_com, opgg_com, box=box_dimensions)[0][0]

        return distance

    except Exception as e:
        # Catch any potential errors during file loading or processing.
        print(f"Could not process file {pdb_file}/{xtc_file}. Error: {e}")
        return None


def main():
    """
    Main function to define file paths and loop through simulation directories.
    """
    # Define the base directory where the simulation folders are located.
    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH"

    print(f"Starting analysis in base directory: {base_dir}\n")

    # We will loop through the five replicate directories, from "Take_1" to "Take_5".
    for i in range(1, 6):
        # Dynamically construct the path to the PDB and XTC files.
        folder_name = f"Take_{i}"
        pdb_file_name = "md_0_1Mu.pdb"
        xtc_file_name = "md_noWater_PBC_unwrapped_1000FRAMES.xtc"

        pdb_path = os.path.join(base_dir, folder_name, pdb_file_name)
        xtc_path = os.path.join(base_dir, folder_name, xtc_file_name)

        # Check that both the topology and trajectory files exist.
        if os.path.exists(pdb_path) and os.path.exists(xtc_path):
            # Call our function to perform the distance calculation.
            dist = calculate_com_distance(pdb_path, xtc_path)

            # If the calculation was successful, print the result.
            if dist is not None:
                print(f"Analysis of {folder_name} (Frame 2 of {xtc_file_name}):")
                print(f"  -> COM Distance (MalE - OpgG): {dist:.2f} Å\n")
        else:
            # If a file is not found, print a warning message.
            if not os.path.exists(pdb_path):
                print(f"File not found: {pdb_path}\n")
            if not os.path.exists(xtc_path):
                print(f"File not found: {xtc_path}\n")


# This standard Python construct ensures that the main() function is called
# only when the script is executed directly.
if __name__ == "__main__":
    main()

