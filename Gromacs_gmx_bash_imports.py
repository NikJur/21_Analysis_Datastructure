import subprocess
import os
import Rid_the_water

def rename_files(name_tpr, new_fileformat=".pdb", postfix=""):
    # Remove the old file format extension
    base_name = os.path.splitext(name_tpr)[0]
    # Add the postfix (if any)
    new_name = f"{base_name}{postfix}"
    # Append the new file format extension
    new_name_with_extension = f"{new_name}{new_fileformat}"
    return new_name_with_extension

def PBC_unwrap(xtc_noWater):
    # Save the current directory
    current_dir = os.getcwd()
    try:
        # Split the input path into directory and filename
        dir_name, filename_xtc_noWater = os.path.split(xtc_noWater)
        # Rename input into output xtc file
        output_name = Rid_the_water.new_name_output_xtc_add_postfix(
            filename_xtc_noWater, "_PBCunwrapped"
        )

        tpr_filename = Rid_the_water.tpr_file_from_xtc_name(xtc_noWater)
        _, name_tpr = os.path.split(tpr_filename)
        pdb_output_name = rename_files(name_tpr, new_fileformat=".pdb", postfix="")

        # Change directory to the path of the file
        os.chdir(dir_name)
        # gmx makes proteins in trajectory whole and recentered, same for tpr and saves as pdb (frame 1)
        command = f"bash -c 'source /ceph/groups/structbio/GROMACS/GROMACS_setup.sh && echo -e \"1\" | gmx trjconv -s {name_tpr} -f {filename_xtc_noWater} -pbc whole -o {output_name} && echo -e \"1\" | gmx trjconv -s {name_tpr} -f {filename_xtc_noWater} -pbc whole -o {pdb_output_name} -dump 0'"
        exit_code = subprocess.run(command, shell=True)
        print(f"Exit code: {exit_code.returncode}")
        if exit_code.returncode == 0:
            print("Commands completed successfully.")
        else:
            print("Commands failed.")
    finally:
        # Change back to the original directory
        os.chdir(current_dir)

def thousand_frames(xtc_noWater):
    # Save the current directory
    current_dir = os.getcwd()
    try:
        # Split the input path into directory and filename
        dir_name, filename_xtc_noWater = os.path.split(xtc_noWater)
        # Rename input into output xtc file
        output_name = Rid_the_water.new_name_output_xtc_add_postfix(
            filename_xtc_noWater, "_PBCunwrapped"
        )

        tpr_filename = Rid_the_water.tpr_file_from_xtc_name(xtc_noWater)
        _, name_tpr = os.path.split(tpr_filename)
        pdb_output_name = rename_files(name_tpr, new_fileformat=".pdb", postfix="")

        # Change directory to the path of the file
        os.chdir(dir_name)
        # gmx makes proteins in trajectory whole and recentered, same for tpr and saves as pdb (frame 1)
        command = f"bash -c 'source /ceph/groups/structbio/GROMACS/GROMACS_setup.sh && echo -e \"1\" | gmx trjconv -s {name_tpr} -f {output_name} -o {output_name[:-4]}_1000FRAMES.xtc -skip 10'"
        exit_code = subprocess.run(command, shell=True)
        print(f"Exit code: {exit_code.returncode}")
        if exit_code.returncode == 0:
            print("Commands completed successfully.")
        else:
            print("Commands failed.")
    finally:
        # Change back to the original directory
        os.chdir(current_dir)


def gromacs_DSSP(xtc_noWater):
    # Save the current directory
    current_dir = os.getcwd()
    try:
        # Split the input path into directory and filename
        dir_name, filename_xtc_noWater = os.path.split(xtc_noWater)

        _, name_tpr = os.path.split(tpr_filename)
        pdb_output_name = rename_files(name_tpr, new_fileformat=".pdb", postfix="")

        # Change directory to the path of the file
        os.chdir(dir_name)
        # gmx perform dssp

        command = f"bash -c source /ceph/groups/structbio/GROMACS/GROMACS-2023.0/bin/GMXRC && echo -e \"1\" | gmx dssp -f {filename_xtc_noWater} -s {name_tpr} -tu ns -o {output_name.dat}"

        exit_code = subprocess.run(command, shell=True)
        print(f"Exit code: {exit_code.returncode}")

        # generate dssp folder if not exists already
        # move .dat file to dssp folder

        if exit_code.returncode == 0:
            print("Commands completed successfully.")
        else:
            print("Commands failed.")
    finally:
        # Change back to the original directory
        os.chdir(current_dir)


# Example usage
if __name__ == "__main__":
    input_xtc_file = "/26_RbsB_only/AF_SIRAH/Take_4/md_2_1002ns_noWater.xtc"
    PBC_unwrap(input_xtc_file)
