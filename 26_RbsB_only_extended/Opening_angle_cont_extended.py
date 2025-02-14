import os
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda
from PIL import Image, ImageDraw, ImageFont


def calculate_angle_from_atoms(atom1, atom2, atom3):
    """
    Calculates the angle between three atoms.

    :param atom1: Atom object (from MDAnalysis).
    :param atom2: Atom object (from MDAnalysis).
    :param atom3: Atom object (from MDAnalysis).
    :return: Angle in degrees.
    """
    # Get coordinates
    coord1 = atom1.position
    coord2 = atom2.position
    coord3 = atom3.position

    # Calculate vectors
    vector1 = coord1 - coord2
    vector2 = coord3 - coord2

    # Calculate angle
    cos_theta = np.dot(vector1, vector2) / (np.linalg.norm(vector1) * np.linalg.norm(vector2))
    angle = np.degrees(np.arccos(cos_theta))
    return angle


def process_xtc_and_pdb(directory, pdb_file, xtc_file, primary_set, fallback_set, chain_id="H"):
    """
    Processes a trajectory file and calculates the angle for each frame.

    :param directory: Path to the directory containing the pdb and xtc files.
    :param pdb_file: PDB file name.
    :param xtc_file: XTC file name.
    :param primary_set: Primary atom set as tuples of (residue_name, residue_id, atom_name).
    :param fallback_set: Fallback atom set as tuples of (residue_name, residue_id, atom_name).
    :param chain_id: Chain ID to focus on.
    """
    # Load the trajectory and topology using MDAnalysis
    pdb_path = os.path.join(directory, pdb_file)
    xtc_path = os.path.join(directory, xtc_file)
    u = mda.Universe(pdb_path, xtc_path)

    # Extract the chain
    print("line 48: chain select, currently: CHAINid")
    # chain = u.select_atoms(f"chainID {chain_id}")   #########################################################cHANGE!!!
    chain = u.select_atoms("protein")

    # Select primary or fallback atoms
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

    # Iterate through frames and calculate angles
    times = []
    angles = []
    for ts in u.trajectory:
        angle = calculate_angle_from_atoms(atom1, atom2, atom3)
        times.append(ts.time)  # Time in picoseconds
        angles.append(angle)

    # Convert times from picoseconds to nanoseconds
    times_ns = [t / 1000 for t in times]  # Divide by 1000 to convert ps to ns

    # Plot the results
    plt.figure(figsize=(6, 4))
    plt.plot(times_ns, angles, label="Opening Angle (degrees)")
    plt.axhline(113.05, color='purple', linestyle='--', label="1BA2_A (Open State)")
    plt.axhline(99.98, color='green', linestyle='--', label="1BA2_B")
    plt.axhline(94.04, color='orange', linestyle='--', label="1URP")
    plt.axhline(66.44, color='r', linestyle='--', label="2DRI (Closed State)")
    plt.xlabel("Time (ns)")
    plt.ylabel("Opening Angle (degrees)")
    plt.title("RbsB Opening Angle Over Simulation Time")
    plt.ylim(55, 125)  # Set the y-axis range
    plt.grid()
    plt.tight_layout()

    # Save plot with legend
    plt.legend()
    output_file_with_legend = os.path.join(directory, "RbsB_opening_angle_vs_time_with_legend.png")
    plt.savefig(output_file_with_legend, dpi=300)
    print(f"Plot with legend saved to {output_file_with_legend}")

    # Remove the legend for the second plot
    legend = plt.gca().get_legend()
    if legend:
        legend.remove()  # Remove the legend only if it exists

    # Save plot without legend
    output_file_without_legend = os.path.join(directory, "RbsB_opening_angle_vs_time_without_legend.png")
    plt.savefig(output_file_without_legend, dpi=600)
    print(f"Plot without legend saved to {output_file_without_legend}")

    # Finally, show the plot to the user
    # plt.show()

    # Close the plot to free up memory
    plt.close()

def create_collage(dir1, output_file, protein_name):
    # Labels for the columns and rows
    column_labels = ["AMBER_extended"]
    row_labels = [f"Take_{i}" for i in range(1, 6)]

    # Directories for columns
    directories = [dir1]

    # Image size and grid settings
    collage_width = 1  # Columns
    collage_height = 5  # Rows
    image_size = (400, 300)  # Resize images to this size (width, height)
    margin = 10  # Margin between images
    font_path = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"  # Adjust if necessary
    font_size = 20

    # Prepare to load images
    images = []
    for dir_path in directories:
        column_images = []
        for take in row_labels:
            img_path = os.path.join(dir_path, take, "RbsB_opening_angle_vs_time_without_legend.png")
            if os.path.exists(img_path):
                img = Image.open(img_path).resize(image_size)
            else:
                # Create a placeholder image if not found
                img = Image.new("RGB", image_size, (255, 255, 255))
                draw = ImageDraw.Draw(img)
                draw.text((10, 10), "Image Not Found", fill="red")
            column_images.append(img)
        images.append(column_images)

    # Create the collage canvas
    total_width = collage_width * (image_size[0] + margin) - margin
    total_height = collage_height * (image_size[1] + margin) - margin + font_size + margin
    collage = Image.new("RGB", (total_width, total_height + font_size + margin), (255, 255, 255))

    # Draw protein title
    try:
        font = ImageFont.truetype(font_path, font_size + 5)  # Larger font for title
    except IOError:
        font = ImageFont.load_default()
    draw = ImageDraw.Draw(collage)
    title_x = total_width // 2
    title_y = margin
    draw.text((title_x, title_y), protein_name, fill="black", anchor="mm", font=font)

    # Draw column labels (under the title)
    label_y = title_y + font_size + margin  # Below the title
    for col_idx, label in enumerate(column_labels):
        label_x = col_idx * (image_size[0] + margin) + image_size[0] // 2
        draw.text((label_x, label_y), label, fill="black", anchor="mm", font=font)

    # Draw the images in the grid
    for row_idx, row_label in enumerate(row_labels):
        for col_idx, img in enumerate(images):
            x = col_idx * (image_size[0] + margin)
            y = row_idx * (image_size[1] + margin) + label_y + font_size + margin
            collage.paste(img[row_idx], (x, y))

    # Save the collage
    collage.save(output_file)
    print(f"Collage saved as {output_file}")


if __name__ == "__main__":
    base_directory_half = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only_extended/"
    ForceFields = ["AMBER_extended"]
    Proteins = ["2DRI_withRibose"]

    pdb_file = "md_0_1002ns.pdb"  # Replace with your PDB file name
    xtc_file = "md_noWater_PBC_unwrapped_1000FRAMES.xtc"  # Replace with your XTC file name

    # Define primary atom set (residue name, residue ID, atom name)
    primary_set = [
        ("LEU", 37, "CA"),
        ("ASP", 264, "CA"),
        ("GLN", 160, "CA")
    ]

    # Define fallback atom set (residue name, residue ID, atom name)
    fallback_set = [
        ("LEU", 62, "CA"),
        ("ASP", 289, "CA"),
        ("GLN", 185, "CA")
    ]
    for field in ForceFields:
        for protein in Proteins:
            base_directory = os.path.join(base_directory_half, f"{protein}_{field}")
            if not os.path.exists(base_directory):
                print(f"Warning: Base directory not found: {base_directory}")
                continue
            # Iterate over subfolders if needed
            for subfolder in os.listdir(base_directory):
                subfolder_path = os.path.join(base_directory, subfolder)
                if os.path.isdir(subfolder_path) and subfolder.startswith("Take_"):  # Ensure it's a directory and starts with "Take_"
                    print(f"Processing folder: {subfolder_path}")
                    try:
                        process_xtc_and_pdb(subfolder_path, pdb_file, xtc_file, primary_set, fallback_set, chain_id="F") #check chainID for FF (SIRAH=F, AMBER=H, CHARMM=H)
                    except FileNotFoundError as e:
                        print(f"FileNotFoundError: {e}")
                    except Exception as e:
                        print(f"Unexpected error: {e}")


    # "Collage"
    for protein in Proteins:
        dir1 = os.path.join(base_directory_half, f"{protein}_{ForceFields[0]}")

        output_file = f"print_angle_of_opening_collage_3x5_{protein}_26_RbsB_only_extended.png"

        create_collage(dir1, output_file, protein)