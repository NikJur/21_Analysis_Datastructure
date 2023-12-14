import MDAnalysis as mda
import os

def new_name_output_xtc_noWater(input_xtc):
    # Split the input path into directory and filename
    dir_name, file_name = os.path.split(input_xtc)
    # Split the filename into name and extension
    name, ext = os.path.splitext(file_name)
    # Append "_noWater" to the name
    new_name = f"{name}_noWater{ext}"
    # Join the directory and the new filename
    output_xtc = os.path.join(dir_name, new_name)
    return output_xtc

def remove_solvent_from_xtc(input_xtc, tpr_file):
    output_xtc = new_name_output_xtc_noWater(input_xtc)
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
    tpr_file = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5/md_0_1Mu.tpr"
    output_xtc_file = new_name_output_xtc_noWater(input_xtc_file)
    remove_solvent_from_xtc(input_xtc_file, tpr_file)