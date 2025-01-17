import os
import numpy as np
import matplotlib.pyplot as plt


def load_sasa_data(xvg_file):
    """Reads the .xvg file and returns time and SASA data."""
    time = []
    sasa = []

    with open(xvg_file, 'r') as file:
        for line in file:
            if line.startswith(('#', '@')):
                continue
            columns = line.split()
            if len(columns) >= 2:
                time.append(float(columns[0]))  # First column: time
                sasa.append(float(columns[2]))  # Third column: SASA part

    return np.array(time), np.array(sasa)


def plot_sasa(domain_1_file, domain_2_file, domain_1_label, domain_2_label, save_path):
    """Plots SASA against time for both domains and saves the plot."""

    time1, sasa1 = load_sasa_data(domain_1_file)
    time2, sasa2 = load_sasa_data(domain_2_file)

    plt.figure(figsize=(10, 6))

    plt.plot(time1, sasa1, label=domain_1_label, color='blue', linestyle='-')
    plt.plot(time2, sasa2, label=domain_2_label, color='green', linestyle='-')

    plt.xlabel('Time (ns)')
    plt.ylabel('SASA (nm²)')
    plt.title('Solvent Accessible Surface Area (SASA) over Time for Domains 1 and 2')
    plt.legend()
    plt.grid(True)
    plt.tight_layout()

    # Save the plot instead of showing it
    plt.savefig(save_path)
    plt.close()


def process_folders(base_folder):
    """Traverse folders and process each Take_* folder to generate plots."""
    for folder_name in os.listdir(base_folder):
        folder_path = os.path.join(base_folder, folder_name)
        if os.path.isdir(folder_path):
            for sub_folder in os.listdir(folder_path):
                if sub_folder.startswith("Take_"):
                    take_folder = os.path.join(folder_path, sub_folder)

                    # Define the file paths for Domain 1 and Domain 2 SASA files
                    domain_1_file = os.path.join(take_folder, "RbsB_D1_SASA.xvg")
                    domain_2_file = os.path.join(take_folder, "RbsB_D2_SASA.xvg")

                    # Define plot save path
                    save_path = os.path.join(take_folder, f"SASA_plot_{folder_name}_{sub_folder}.png")

                    # Labels for the domains
                    domain_1_label = "RbsB Domain 1"
                    domain_2_label = "RbsB Domain 2"

                    # Check if the files exist and plot
                    if os.path.exists(domain_1_file) and os.path.exists(domain_2_file):
                        plot_sasa(domain_1_file, domain_2_file, domain_1_label, domain_2_label, save_path)
                        print(f"Plot saved at: {save_path}")
                    else:
                        print(f"Files not found in {take_folder}")


from PIL import Image


def create_collage(image_folder, save_path, collage_size=(2, 3), image_size=(400, 400)):
    """
    Creates a collage from PNG images starting with 'SASA' found recursively in the specified folder.

    Parameters:
    - image_folder: the folder containing the PNG images in subfolders.
    - save_path: the path where the final collage will be saved.
    - collage_size: (rows, cols) the grid size of the collage.
    - image_size: the size (width, height) to resize each image to fit the grid.
    """
    images = []

    # Recursively load PNG images starting with 'SASA'
    for root, dirs, files in os.walk(image_folder):
        for filename in files:
            if filename.startswith("SASA") and filename.endswith(".png"):
                img_path = os.path.join(root, filename)
                img = Image.open(img_path)
                img = img.resize(image_size)  # Resize to ensure uniformity in collage
                images.append(img)

    if not images:
        print("No images found starting with 'SASA' in the folder.")
        return

    # Calculate collage dimensions
    collage_width = collage_size[1] * image_size[0]
    collage_height = collage_size[0] * image_size[1]

    # Create a blank canvas for the collage
    collage_image = Image.new('RGB', (collage_width, collage_height), color='white')

    # Paste each image into the collage
    for index, img in enumerate(images):
        row = index // collage_size[1]
        col = index % collage_size[1]
        x_offset = col * image_size[0]
        y_offset = row * image_size[1]
        collage_image.paste(img, (x_offset, y_offset))

        # Stop if collage is full
        if index >= collage_size[0] * collage_size[1] - 1:
            break

    # Save the collage
    collage_image.save(save_path)
    print(f"Collage saved at: {save_path}")



if __name__ == "__main__":
    # Replace with the actual base directory you want to start with
    base_folder = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/"
    # process_folders(base_folder)

    # Folder containing the PNG images
    image_folder = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/"
    # Save the collage to this file
    save_path = "sasa_collage_12_charmm.png"
    # Define collage size (rows, cols) and image size (width, height)
    collage_size = (1, 5)  # Change based on the number of images you have
    image_size = (400, 400)  # Adjust based on your desired image size in the collage

    # Create the collage
    create_collage(image_folder, save_path, collage_size=collage_size, image_size=image_size)

