import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.image import imread


# Load the data from the xvg file
def load_rmsd_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)


# Plot the RMSD values for a group of sub-subfolders
def plot_rmsd_group(group_name, folder_data):
    plt.figure(figsize=(6, 4), dpi=600)

    for subfolder, data in folder_data.items():
        time_ns = data[:, 0] / 1000  # Convert time from ps to ns
        rmsd_total = data[:, 1]
        plt.plot(time_ns, rmsd_total, label=subfolder)

    plt.title(f'Root Mean Square Deviation (RMSD): {group_name}')
    plt.xlabel('Time (ns)')
    plt.ylabel('RMSD (nm)')
    plt.ylim(0.0, 1.0)  # Adjust y-axis range for typical RMSD values (customize if needed)
    plt.legend()
    plt.grid(True)
    filename = f"{group_name}_rmsd.png"
    plt.savefig(filename)
    plt.close()
    print(f"Plot saved as {filename}")
    return filename


# Create a collage of the saved plots
def create_collage(image_files, output_filename="RMSD_collage.png"):
    # Sort filenames alphabetically to maintain logical order
    sorted_files = sorted(image_files)

    fig, axes = plt.subplots(6, 3, figsize=(10, 10), dpi=600)  # 2x3 grid
    axes = axes.ravel()

    for idx, image_file in enumerate(sorted_files):
        if idx < len(axes):
            img = imread(image_file)
            axes[idx].imshow(img)
            axes[idx].axis('off')
            axes[idx].set_title(os.path.splitext(os.path.basename(image_file))[0])

    # Hide unused axes if there are fewer than 6 images
    for idx in range(len(sorted_files), len(axes)):
        axes[idx].axis('off')

    plt.tight_layout()
    plt.savefig(output_filename)
    plt.close()
    print(f"Collage saved as {output_filename}")


# Main script
def main():
    base_dir = '.'  # Base directory to start looking for subfolders
    group_data = {}
    saved_plots = []

    # Traverse the directory structure
    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file == "RbsB_rmsd.xvg":  # Replace with the filename convention for RMSD files
                group_name = os.path.basename(os.path.dirname(root))  # Parent folder name
                subfolder_name = os.path.basename(root)  # Sub-subfolder name
                filepath = os.path.join(root, file)

                if group_name not in group_data:
                    group_data[group_name] = {}

                data = load_rmsd_data(filepath)
                group_data[group_name][subfolder_name] = data

    # Generate plots for each group
    for group_name, folder_data in group_data.items():
        saved_plot = plot_rmsd_group(group_name, folder_data)
        saved_plots.append(saved_plot)

    # Create a collage from all saved plots
    create_collage(saved_plots)


if __name__ == "__main__":
    main()
