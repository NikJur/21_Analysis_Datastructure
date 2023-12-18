import subprocess
import os

def tpr_to_pdb_bash_gromacs(path_to_execute_in):
    # Change directory to the specified path
    os.chdir(path_to_execute_in)

    # Assuming gmx is the GROMACS executable, replace it with the actual commands you need
    command = "gmx trjconv -s input.tpr -f input.trr -o output1.pdb && another_command with its arguments"

    exit_code = subprocess.run(command, shell=True)
    print(f"Exit code: {exit_code.returncode}")

    if exit_code.returncode == 0:
        print("Commands completed successfully.")
    else:
        print("Commands failed.")


# Example usage
if __name__ == "__main__":
    tpr_to_pdb_bash_gromacs

