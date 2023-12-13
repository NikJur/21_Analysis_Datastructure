import MDAnalysis as mda

def remove_solvent_from_xtc(input_xtc, output_xtc, tpr_file):
    # Load the trajectory
    u = mda.Universe(tpr_file, input_xtc)
    # Select protein only -> new universe
    protein_selection = u.select_atoms("protein")
    # Write the new trajectory without solvent
    with mda.Writer(output_xtc, protein_selection.n_atoms) as writer:
        for ts in u.trajectory:
            writer.write(protein_selection)



# Example usage:
input_xtc_file = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5/md_0_1Mu.xtc"
output_xtc_file = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5/md_0_1Mu_noWater.xtc"
tpr_file = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5/md_0_1Mu.tpr"

#remove_solvent_from_xtc(input_xtc_file, output_xtc_file, tpr_file)
remove_solvent_from_tpr(input_xtc_file, output_pdb_file, tpr_file)