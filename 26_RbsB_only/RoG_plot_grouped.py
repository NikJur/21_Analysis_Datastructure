import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.image import imread

# Load the data from the xvg file
def load_gyrate_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)

# Plot the RoG values for a group of sub-subfolders
def plot_gyrate_group(group_name, folder_data):
    plt.figure(figsize=(6, 4), dpi=600)
    
    for subfolder, data in folder_data.items():
        time_ns = data[:, 0] / 1000  # Convert time from ps to ns
        rg_total = data[:, 1]
        plt.plot(time_ns, rg_total, label=subfolder)

    # group_name = group_name.split("_", 2)[:2]
    # group_name = "_".join(group_name)

    # Add dashed horizontal lines at X-ray structure values
    plt.axhline(2.0891, color='purple', linestyle='--', label="2.0891")
    plt.axhline(2.0480, color='green', linestyle='--', label="2.0480")
    plt.axhline(2.0214, color='yellow', linestyle='--', label="2.0214")
    plt.axhline(1.9217, color='red', linestyle='--', label="1.9217")

    # plt.title(f'{group_name}')
    plt.xlabel('Time (ns)', fontsize=16)
    plt.ylabel('Radius of Gyration (nm)', fontsize=16)
    plt.ylim(1.8, 2.2)  # Set y-axis range to 1.8 to 2.2
    plt.xticks(fontsize=14)  # Adjust x-axis tick font size
    plt.yticks(fontsize=14)  # Adjust y-axis tick font size
    # plt.legend()
    plt.grid(True)
    filename = f"{group_name}_gyrate.png"
    plt.savefig(filename)
    plt.close()
    print(f"Plot saved as {filename}")
    return filename

# Create a collage of the saved plots
def create_collage(image_files, output_filename="RoG_collage.png"):
    # Sort filenames alphabetically to maintain logical order
    sorted_files = sorted(image_files)
    # row_labels = ["1ba2_A", "1ba2_B", "1urp", "2DRI", "2DRI_withRibose", "AF-P02925"]
    # col_labels = ["AMBER", "CHARMM", "SIRAH"]

    fig, axes = plt.subplots(6, 3, figsize=(10, 10), dpi=600)  # 2x3 grid
    axes = axes.ravel()
    
    for idx, image_file in enumerate(sorted_files):
        if idx < len(axes):
            img = imread(image_file)
            axes[idx].imshow(img)
            axes[idx].axis('off')
            # axes[idx].set_title(os.path.splitext(os.path.basename(image_file))[0])

    # Add column labels
    # for col, label in enumerate(col_labels):
    #     fig.text(0.17 + col * 0.33, 0.99, label, ha='center', va='top', fontsize=14, fontweight='bold')
    # # Add row labels
    # for row, label in enumerate(row_labels):
    #     fig.text(0.005, 0.85 - row * 0.14, label, ha='left', va='center', fontsize=12, fontweight='bold', rotation=90)

    # # Hide unused axes if there are fewer than 6 images
    # for idx in range(len(sorted_files), len(axes)):
    #     axes[idx].axis('off')
    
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
            if file == "RbsB_gyrate.xvg":
                group_name = os.path.basename(os.path.dirname(root))  # Parent folder name
                subfolder_name = os.path.basename(root)  # Sub-subfolder name
                filepath = os.path.join(root, file)

                if group_name not in group_data:
                    group_data[group_name] = {}

                data = load_gyrate_data(filepath)
                group_data[group_name][subfolder_name] = data

    # Generate plots for each group
    for group_name, folder_data in group_data.items():
        saved_plot = plot_gyrate_group(group_name, folder_data)
        saved_plots.append(saved_plot)
    
    # Create a collage from all saved plots
    create_collage(saved_plots)

if __name__ == "__main__":
    main()

