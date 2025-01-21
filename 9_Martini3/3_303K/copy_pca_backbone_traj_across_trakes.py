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
        # Copy md_1000_backbone.xtc from Take folder to target folder in current directory
        source_file = os.path.join(current_dir, take_folder, f"{file_prefix}_backbone.{postfix}")
        if os.path.exists(source_file):
            destination_file = os.path.join(target_dir, f"{chr(64+i)}_{file_prefix}_backbone.{postfix}")
            shutil.copyfile(source_file, destination_file)
            print(f"Copied {file_prefix}_backbone.{postfix} from {take_folder} to {target_name}_results folder.")
        else:
            print(f"File {file_prefix}_backbone.{postfix} not found in {take_folder}. Skipping.")

def main():
    # Call process_data for the specific file we are looking for
    process_data("backbone", "md_1000", "xtc")

if __name__ == "__main__":
    main()
