import MDAnalysis as mda
import os
import glob

def new_name_output_xtc_add_postfix(input_xtc, postfix_string):
    # Split the input path into directory and filename
    dir_name, file_name = os.path.split(input_xtc)
    # Split the filename into name and extension
    name, ext = os.path.splitext(file_name)
    # Append "_noWater" to the name
    new_name = f"{name}{postfix_string}{ext}"
    # Join the directory and the new filename
    output_xtc = os.path.join(dir_name, new_name)
    return output_xtc


def tpr_file_from_xtc_name(file_path):
    # Split the input path into directory and filename
    dir_name, _ = os.path.split(file_path)
    # Create the search pattern for TPR files in the same directory
    tpr_pattern = os.path.join(dir_name, '*.tpr')
    # Use glob to find TPR files matching the pattern
    tpr_files = glob.glob(tpr_pattern)
    # Check if any TPR files are found
    if not tpr_files:
        # Raise an exception if no TPR file is found
        raise FileNotFoundError(f"No matching TPR file found in {dir_name}")
    # Return the path of the first TPR file found
    return tpr_files[0]

def remove_solvent_from_xtc(input_xtc):
    output_xtc = new_name_output_xtc_add_postfix(input_xtc, "_noWater")
    tpr_file = tpr_file_from_xtc_name(input_xtc)
    # Load the trajectory
    u = mda.Universe(tpr_file, input_xtc)
    # Select protein only -> new universe
    protein_selection = u.select_atoms("protein")
    # Write the new trajectory without solvent
    with mda.Writer(output_xtc, protein_selection.n_atoms) as writer:
        for ts in u.trajectory:
            writer.write(protein_selection)

# Example usage:
if __name__ == "__main__":
    input_xtc_file = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5/md_0_1Mu.xtc"
    remove_solvent_from_xtc(input_xtc_file)