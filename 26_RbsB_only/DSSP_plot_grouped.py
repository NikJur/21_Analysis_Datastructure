import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.image import imread


# Load the DSSP matrix from a file
def load_dssp_matrix(filename):
    dssp_data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            dssp_data.append([ord(char) for char in line.strip()])  # Convert characters to ASCII
    return np.array(dssp_data)


# Plot DSSP curves for a group of sub-subfolders
def plot_dssp_group(group_name, folder_data):
    plt.figure(figsize=(6, 4), dpi=600)

    for subfolder, data in folder_data.items():
        # Calculate DSSP percentages
        total_counts = np.sum(data != ord('-'), axis=1)  # Count residues that are not '-'
        counts_alpha_helix = np.sum(
            (data == ord('H')) | (data == ord('G')) | (data == ord('I')) | (data == ord('P')), axis=1)
        counts_beta_structures = np.sum((data == ord('B')) | (data == ord('E')), axis=1)
        counts_other_structures = np.sum(
            (data == ord('S')) | (data == ord('T')) | (data == ord('=')) | (data == ord('~')), axis=1)

        percentages_alpha_helix = (counts_alpha_helix / total_counts) * 100
        percentages_beta_structures = (counts_beta_structures / total_counts) * 100
        percentages_other_structures = (counts_other_structures / total_counts) * 100

        # Time in frames (assume frame index corresponds to time steps)
        time = np.linspace(0, 1.0, len(percentages_alpha_helix))

        # Plot percentages using fixed colors
        plt.plot(time, percentages_alpha_helix, color='red')
        plt.plot(time, percentages_beta_structures, color='yellow')
        plt.plot(time, percentages_other_structures, color='green')

    # Add plot title and labels
    # plt.title(f'DSSP Curves: {group_name}')
    plt.xlabel('Time (μs)', fontsize=22)
    plt.ylabel('Percentage (%)', fontsize=22)
    plt.tick_params(labelsize=18)
    plt.ylim(0, 100)  # Percentages range from 0 to 100
    plt.grid(True)
    plt.tight_layout()

    # Add fixed legend entries for all DSSP curves
    # plt.legend(
    #     [
    #         "Alpha Helix (Take 1-5)",
    #         "Beta Structures (Take 1-5)",
    #         "Other Structures (Take 1-5)"
    #     ],
    #     loc='upper right'
    # )

    filename = f"{group_name}_dssp.png"
    plt.savefig(filename)
    plt.close()
    print(f"Plot saved as {filename}")
    return filename


# Create a collage of the saved plots
def create_collage(image_files, output_filename="DSSP_collage.png"):
    # Sort filenames alphabetically to maintain logical order
    sorted_files = sorted(image_files)

    fig, axes = plt.subplots(6, 3, figsize=(10, 10), dpi=600)  # 2x3 grid
    axes = axes.ravel()

    for idx, image_file in enumerate(sorted_files):
        if idx < len(axes):
            img = imread(image_file)
            axes[idx].imshow(img)
            axes[idx].axis('off')
            # axes[idx].set_title(os.path.splitext(os.path.basename(image_file))[0])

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
            if file == "RbsB_dssp.dat":  # Replace with the filename convention for DSSP files
                group_name = os.path.basename(os.path.dirname(root))  # Parent folder name
                subfolder_name = os.path.basename(root)  # Sub-subfolder name
                filepath = os.path.join(root, file)

                if group_name not in group_data:
                    group_data[group_name] = {}

                dssp_matrix = load_dssp_matrix(filepath)
                group_data[group_name][subfolder_name] = dssp_matrix

    # Generate plots for each group
    for group_name, folder_data in group_data.items():
        saved_plot = plot_dssp_group(group_name, folder_data)
        saved_plots.append(saved_plot)

    # Create a collage from all saved plots
    create_collage(saved_plots)


if __name__ == "__main__":
    main()
