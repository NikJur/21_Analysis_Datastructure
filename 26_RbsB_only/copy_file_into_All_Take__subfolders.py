import os
import shutil

# Define the file to copy
source_file = "RbsB_backbone_reference.pdb"

# Check if the source file exists
if not os.path.exists(source_file):
    print(f"Source file '{source_file}' does not exist!")
    exit(1)

# Walk through all directories recursively
for root, dirs, files in os.walk("."):
    for folder in dirs:
        if folder.startswith("Take_"):
            destination = os.path.join(root, folder, source_file)
            try:
                shutil.copy(source_file, destination)
                print(f"Copied '{source_file}' to '{os.path.join(root, folder)}'")
            except Exception as e:
                print(f"Failed to copy to '{os.path.join(root, folder)}': {e}")

print("Done!")

