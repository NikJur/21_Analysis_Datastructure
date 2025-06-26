import os

# Define the target filename and new filename
target_file = "md_2_1002ns_noWater_PBCunwrapped_1000FRAMES.xtc"
new_filename = "md_noWater_PBC_unwrapped_1000FRAMES.xtc"

# Get the current working directory
root_dir = os.getcwd()

# Walk through all directories and subdirectories
for dirpath, _, filenames in os.walk(root_dir):
    if target_file in filenames:
        old_path = os.path.join(dirpath, target_file)
        new_path = os.path.join(dirpath, new_filename)
        
        # Rename the file
        os.rename(old_path, new_path)
        print(f"Renamed: {old_path} → {new_path}")

print("Renaming complete.")

