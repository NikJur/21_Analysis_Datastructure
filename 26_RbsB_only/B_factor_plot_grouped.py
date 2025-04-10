import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.image import imread
from Bio.PDB import PDBParser

# Define which Takes to include per group
takes_to_include = {
    "2DRI_withRibose_AMBER": ["Take_1", "Take_2", "Take_3", "Take_4", "Take_5", "Take_6"],
    "2DRI_withRibose_CHARMM": ["Take_2", "Take_3", "Take_4", "Take_5", "Take_6", "Take_7"],
    "2DRI_withRibose_SIRAH": ["Take_1", "Take_5", "Take_7"]
}

def extract_bfactors_from_pdb(pdb_path):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("struct", pdb_path)

    b_factors = {}
    for model in structure:
        for chain in model:
            for residue in chain:
                if 'CA' in residue:
                    res_id = residue.get_id()[1]
                    b_factors[res_id] = residue['CA'].get_bfactor()

    print(f"[DEBUG] Parsed {len(b_factors)} B-factors from {pdb_path}")
    return b_factors


# Convert RMSF to B-factor
def rmsf_to_bfactor(rmsf_values):
    return (8 * np.pi**2 * rmsf_values**2) / 3

# Load the data from the xvg file
def load_rmsf_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)

# Plot the RMSF values and corresponding B-factor
def plot_rmsf_group(group_name, folder_data):
    plt.figure(figsize=(6, 4), dpi=600)

    all_residues = []
    all_bfactors = []

    for subfolder, data in folder_data.items():
        residue_numbers = data[:, 0]
        rmsf_values = data[:, 1]
        b_factors = rmsf_to_bfactor(rmsf_values)

        all_residues.append(residue_numbers)
        all_bfactors.append(b_factors)

    all_residues = np.array(all_residues)
    all_bfactors = np.array(all_bfactors)

    if not np.all(np.all(all_residues == all_residues[0])):
        raise ValueError("Residue numbering is inconsistent across subfolders!")

    mean_bfactor = np.mean(all_bfactors, axis=0)
    std_bfactor = np.std(all_bfactors, axis=0)
    residues = np.arange(1, len(mean_bfactor) + 1)

    # Plot black average line and shaded SD
    plt.plot(residues, mean_bfactor, color='black', label='Avg Sim B-factor')
    plt.fill_between(residues, mean_bfactor - std_bfactor, mean_bfactor + std_bfactor,
                     color='gray', alpha=0.4, label='Sim Std Dev')

    # Add red line from PDB B-factors if available
    # Get correct PDB name and path
    pdb_name = group_name.split('_')[0]  # Default to the first part

    # If the pdb_name is '1ba2', use the third part of group_name
    if pdb_name == '1ba2':
        pdb_name = group_name.split('_')[1]

    pdb_path = f"/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/X_ray_conformation_mapping/{pdb_name}.pdb"

    if os.path.exists(pdb_path):
        pdb_bfactors = extract_bfactors_from_pdb(pdb_path)
        pdb_vals = list(pdb_bfactors.values())[:len(residues)]
        pdb_vals = np.array(pdb_vals) / 100.0  # Å² → nm²
        # Plot red line for X-ray B-factors
        if not np.all(np.isnan(pdb_vals)):
            plt.plot(residues, pdb_vals, color='green', label='X-ray B-factor')
        else:
            print(f"Warning: No valid B-factors found for {group_name}")

    plt.xlabel('Residue Number', fontsize=12)
    plt.ylabel('B-factor (nm²)', fontsize=14)
    plt.ylim(0.0, 5.0)
    plt.xticks(fontsize=11)
    plt.yticks(fontsize=12)
    plt.grid(True)
    plt.legend()
    filename = f"{group_name}_bfactor.png"
    plt.savefig(filename)
    plt.close()
    print(f"Plot saved as {filename}")
    return filename



# Create a collage of images
def create_collage(image_files, output_filename="B_factor_collage.png"):
    sorted_files = sorted(image_files)
    fig, axes = plt.subplots(6, 3, figsize=(10, 10), dpi=600)
    axes = axes.ravel()

    for idx, image_file in enumerate(sorted_files):
        if idx < len(axes):
            img = imread(image_file)
            axes[idx].imshow(img)
            axes[idx].axis('off')

    for idx in range(len(sorted_files), len(axes)):
        axes[idx].axis('off')

    plt.tight_layout(pad=0.1)
    plt.savefig(output_filename)
    plt.close()
    print(f"Collage saved as {output_filename}")

# Main script
def main():
    base_dir = '.'
    group_data = {}
    saved_plots = []

    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file == "RbsB_rmsf_last800_toFirstFrame.xvg":
                group_name = os.path.basename(os.path.dirname(root))
                subfolder_name = os.path.basename(root)
                filepath = os.path.join(root, file)

                if group_name not in group_data:
                    group_data[group_name] = {}

                # Skip subfolders not in the allowed list for this group (if specified)
                if group_name in takes_to_include:
                    if subfolder_name not in takes_to_include[group_name]:
                        continue

                data = load_rmsf_data(filepath)
                group_data[group_name][subfolder_name] = data

    for group_name, folder_data in group_data.items():
        saved_plot = plot_rmsf_group(group_name, folder_data)
        saved_plots.append(saved_plot)

    create_collage(saved_plots)

if __name__ == "__main__":
    main()
