import os
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda
from matplotlib.image import imread


def calculate_angle_from_atoms(atom1, atom2, atom3):
    """Calculates the angle between three atoms."""
    coord1 = atom1.position
    coord2 = atom2.position
    coord3 = atom3.position

    vector1 = coord1 - coord2
    vector2 = coord3 - coord2

    cos_theta = np.dot(vector1, vector2) / (np.linalg.norm(vector1) * np.linalg.norm(vector2))
    angle = np.degrees(np.arccos(cos_theta))
    return angle


def process_xtc_and_pdb(directory, pdb_file, xtc_file, primary_set, fallback_set, chain_id="H"):
    """Processes a trajectory file and calculates the angle for each frame."""
    pdb_path = os.path.join(directory, pdb_file)
    xtc_path = os.path.join(directory, xtc_file)
    u = mda.Universe(pdb_path, xtc_path)

    chain = u.select_atoms("protein")

    try:
        atom1 = \
        chain.select_atoms(f"resname {primary_set[0][0]} and resid {primary_set[0][1]} and name {primary_set[0][2]}")[0]
        atom2 = \
        chain.select_atoms(f"resname {primary_set[1][0]} and resid {primary_set[1][1]} and name {primary_set[1][2]}")[0]
        atom3 = \
        chain.select_atoms(f"resname {primary_set[2][0]} and resid {primary_set[2][1]} and name {primary_set[2][2]}")[0]
    except IndexError:
        print("Primary set not found. Using fallback set...")
        atom1 = chain.select_atoms(
            f"resname {fallback_set[0][0]} and resid {fallback_set[0][1]} and name {fallback_set[0][2]}")[0]
        atom2 = chain.select_atoms(
            f"resname {fallback_set[1][0]} and resid {fallback_set[1][1]} and name {fallback_set[1][2]}")[0]
        atom3 = chain.select_atoms(
            f"resname {fallback_set[2][0]} and resid {fallback_set[2][1]} and name {fallback_set[2][2]}")[0]

    angles = []
    for ts in u.trajectory:
        angle = calculate_angle_from_atoms(atom1, atom2, atom3)
        angles.append(angle)

    return angles


def create_density_plot(angles, output_file):
    """Creates a density plot (histogram) from the angles."""
    bin_range = (np.min(angles), np.max(angles)) #which values are included ie from min to max everything

    plt.figure(figsize=(6, 4))
    plt.hist(angles, bins=30, density=True, color='skyblue', alpha=0.7, range=bin_range)
    plt.title("Density Plot of Opening Angle")
    plt.xlabel("Opening Angle (degrees)")
    plt.ylabel("Density")
    plt.grid(True)
    plt.tight_layout()

    plt.axvline(113.05, color='purple', linestyle='--', label="1BA2_A (Open State)")
    plt.axvline(99.98, color='green', linestyle='--', label="1BA2_B")
    plt.axvline(94.04, color='orange', linestyle='--', label="1URP")
    plt.axvline(66.44, color='r', linestyle='--', label="2DRI (Closed State)")

    plt.xlim(55, 125)  # Set x-axis range
    plt.ylim(0, 0.18)   # Set y-axis range

    plt.savefig(output_file, dpi=600)
    print(f"Density plot saved to {output_file}")

    plt.close()


def create_opening_angle_collage(image_files, output_filename="Opening_Angle_Density_Collage.png"):
    """Create a collage of opening angle density plots."""
    sorted_files = sorted(image_files)

    fig, axes = plt.subplots(6, 3, figsize=(10, 10), dpi=600)  # Adjust grid size as needed
    axes = axes.ravel()

    for idx, image_file in enumerate(sorted_files):
        if idx < len(axes):
            img = imread(image_file)
            axes[idx].imshow(img)
            axes[idx].axis('off')

            title = os.path.splitext(os.path.basename(image_file))[0].replace("_opening_angle_density", "")
            axes[idx].set_title(title, fontsize=8)

    for idx in range(len(sorted_files), len(axes)):
        axes[idx].axis('off')

    plt.tight_layout()
    plt.savefig(output_filename, dpi=600)
    plt.close()
    print(f"Collage saved as {output_filename}")


if __name__ == "__main__":
    base_directory_half = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/"
    ForceFields = ["AMBER", "CHARMM", "SIRAH"]
    Proteins = ["2DRI", "AF", "2DRI_withRibose", "1urp_actual", "1ba2_A", "1ba2_B"]

    pdb_file = "md_0_1002ns.pdb"
    xtc_file = "md_noWater_PBC_unwrapped_1000FRAMES.xtc"

    primary_set = [("LEU", 37, "CA"), ("ASP", 264, "CA"), ("GLN", 160, "CA")]
    fallback_set = [("LEU", 62, "CA"), ("ASP", 289, "CA"), ("GLN", 185, "CA")]

    all_image_files = []

    for field in ForceFields:
        for protein in Proteins:
            base_directory = os.path.join(base_directory_half, f"{protein}_{field}")
            if not os.path.exists(base_directory):
                print(f"Warning: Base directory not found: {base_directory}")
                continue

            all_angles = []
            for subfolder in os.listdir(base_directory):
                subfolder_path = os.path.join(base_directory, subfolder)
                if os.path.isdir(subfolder_path) and subfolder.startswith("Take_"):
                    print(f"Processing folder: {subfolder_path}")
                    try:
                        angles = process_xtc_and_pdb(subfolder_path, pdb_file, xtc_file, primary_set, fallback_set,
                                                     chain_id="F")
                        all_angles.extend(angles)
                    except FileNotFoundError as e:
                        print(f"FileNotFoundError: {e}")
                    except Exception as e:
                        print(f"Unexpected error: {e}")

            output_file = os.path.join(base_directory_half, f"{protein}_{field}_opening_angle_density.png")
            create_density_plot(all_angles, output_file)
            all_image_files.append(output_file)

    # Create collage of all density plots
    if all_image_files:
        create_opening_angle_collage(all_image_files, output_filename="Opening_Angle_Density_Collage.png")

