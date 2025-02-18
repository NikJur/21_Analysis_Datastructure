import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.image import imread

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

    for subfolder, data in folder_data.items():
        residue_numbers = data[:, 0]  # Residue numbers
        rmsf_values = data[:, 1]  # RMSF values
        b_factors = rmsf_to_bfactor(rmsf_values)  # Convert RMSF to B-factor
        plt.plot(residue_numbers, b_factors, label=subfolder)

    plt.xlabel('Residue Number', fontsize=12)
    plt.ylabel('B-factor (nm²)', fontsize=14)
    plt.ylim(0.0, 9.5)
    plt.xticks(fontsize=11)
    plt.yticks(fontsize=12)
    plt.grid(True)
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
            if file == "RbsB_rmsf.xvg":
                group_name = os.path.basename(os.path.dirname(root))
                subfolder_name = os.path.basename(root)
                filepath = os.path.join(root, file)

                if group_name not in group_data:
                    group_data[group_name] = {}

                data = load_rmsf_data(filepath)
                group_data[group_name][subfolder_name] = data

    for group_name, folder_data in group_data.items():
        saved_plot = plot_rmsf_group(group_name, folder_data)
        saved_plots.append(saved_plot)

    create_collage(saved_plots)

if __name__ == "__main__":
    main()
