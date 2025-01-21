import os
import shutil

def copy_and_rename_files(proteins):
    # Get the current directory
    current_dir = os.getcwd()

    # Iterate through each protein
    for protein in proteins:
        # Create the destination folder if it doesn't exist
        destination_folder = os.path.join(current_dir, protein + "_across_takes", "SASA_results")
        if not os.path.exists(destination_folder):
            os.makedirs(destination_folder)

        # Loop through each "Take_*" folder
        for take_folder in os.listdir(current_dir):
            if take_folder.startswith("Take_") and os.path.isdir(os.path.join(current_dir, take_folder)):
                sasa_results_folder = os.path.join(current_dir, take_folder, "SASA_results")
                # Check if "SASA_results" folder exists in the current "Take_*" folder
                if os.path.exists(sasa_results_folder):
                    # Get the path of the file "RbsB_SASA.xvg" in the "SASA_results" folder
                    source_file = os.path.join(sasa_results_folder, protein + "_SASA.xvg")
                    # Check if the file exists
                    if os.path.isfile(source_file):
                        # Extract the take number from the folder name
                        take_number = take_folder.split("_")[1]
                        # Determine the destination file name
                        destination_file = os.path.join(destination_folder, protein + f"_SASA_{take_number}.xvg")
                        # Copy and rename the file to the destination folder
                        shutil.copy(source_file, destination_file)
                        print(f"Copied {source_file} to {destination_file}")
                    else:
                        print(f"File '{protein}_SASA.xvg' not found in {sasa_results_folder}")
                else:
                    print(f"Folder 'SASA_results' not found in {take_folder}")

if __name__ == "__main__":
    proteins = ["RbsB", "SpeA", "FkpA"]
    copy_and_rename_files(proteins)
