import os
import shutil

def process_data(target_name, file_prefix, postfix):
    # Create the target folder in the current directory
    current_dir = os.getcwd()
    target_dir = os.path.join(current_dir, f"{target_name}_results")
    os.makedirs(target_dir, exist_ok=True)
    
    # Loop through Take folders
    take_folders = [f for f in os.listdir(current_dir) if os.path.isdir(os.path.join(current_dir, f)) and f.startswith("Take_")]
    for i, take_folder in enumerate(take_folders, start=1):
        take_target_dir = os.path.join(current_dir, take_folder, f"{target_name}_results")
        if os.path.exists(take_target_dir):
            # Copy {file_prefix}_rmsd.dat from Take folder to target folder in current directory
            source_file = os.path.join(take_target_dir, f"{file_prefix}_{target_name}_{postfix}.dat")
            if os.path.exists(source_file):
                destination_file = os.path.join(target_dir, f"{chr(64+i)}_{target_name}_{postfix}.dat")
                shutil.copyfile(source_file, destination_file)
                print(f"Copied {file_prefix}_{target_name}_{postfix}.dat from {take_folder} to {target_name}_results folder.")
            else:
                print(f"File {file_prefix}_{target_name}_{postfix}.dat not found in {take_folder}. Skipping.")
        else:
            print(f"{target_name}_results folder not found in {take_folder}. Skipping.")

def main():
    # Call process_data twice, once for rmsd and once for rmsf
    #process_data("rmsd", "B", "alpha_44_70")
    #process_data("rmsd", "B", "alpha_76_86")
    #process_data("rmsd", "B", "alpha_95_103_105_137")
    process_data("rmsd", "B", "alpha_200_206")

if __name__ == "__main__":
    main()
