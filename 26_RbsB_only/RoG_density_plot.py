import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.image import imread


def load_rog_data(filename):
    """Load RoG data from a file."""
    data = []
    try:
        with open(filename, 'r') as file:
            for line in file:
                if line.startswith(('@', '#')):  # Skip header lines
                    continue
                values = list(map(float, line.split()))
                data.append(values)
        return np.array(data)
    except Exception as e:
        print(f"Error reading file {filename}: {e}")
        return None


def plot_rog_density_combined(force_field, protein_data):
    """Plot RoG density for a single force field comparing 6 structures."""
    if not protein_data:
        print(f"No data found for force field {force_field}. Skipping plot.")
        return None

    plt.figure(figsize=(6, 4))
    colors = ['blue', 'red', 'yellow', 'black', 'orange', 'pink']
    labels = ['AF', '2DRI', '2DRI_withRibose', '1ba2_A', '1ba2_B', '1urp_actual']

    expected_order = ['AF', '2DRI', '2DRI_withRibose', '1ba2_A', '1ba2_B', '1urp_actual']
    sorted_proteins = [p for p in expected_order if p in protein_data]

    all_rog_values = []

    for idx, protein_name in enumerate(sorted_proteins):
        combined_data = protein_data[protein_name]
        if combined_data is None or len(combined_data) == 0:
            continue
        rog_values = combined_data[:, 1]
        all_rog_values.extend(rog_values)
        plt.hist(rog_values, bins=30, density=True, alpha=0.5, label=f"{protein_name} ({labels[idx]})",
                 color=colors[idx])

    bin_range = (np.min(all_rog_values), np.max(all_rog_values))
    plt.hist(all_rog_values, bins=30, density=True, alpha=0.5, label="Combined RoG", color='gray', range=bin_range)

    plt.xlim(1.85, 2.20)  # Adjusted x-axis range for RoG
    plt.ylim(0, 40)    # Adjusted y-axis range for RoG

    plt.title(f'RoG Density Comparison: {force_field}')
    plt.xlabel('Radius of Gyration (nm)')
    plt.ylabel('Density')
    plt.legend()
    plt.grid(True)

    filename = f"RoG_Density_{force_field}.png"
    plt.savefig(filename, dpi=600)
    plt.close()
    print(f"Plot saved as {filename}")
    return filename


def plot_rog_density_for_protein(force_field, protein_data, protein_name_to_plot):
    """Plot RoG density for a specific protein."""
    if not protein_data or protein_name_to_plot not in protein_data:
        print(f"No data found for {protein_name_to_plot} in force field {force_field}. Skipping plot.")
        return None

    plt.figure(figsize=(6, 4))
    color = 'skyblue'

    combined_data = protein_data[protein_name_to_plot]
    if combined_data is None or len(combined_data) == 0:
        return None

    rog_values = combined_data[:, 1]
    bin_range = (np.min(rog_values), np.max(rog_values))

    plt.hist(rog_values, bins=30, density=True, alpha=0.7, label=protein_name_to_plot, color=color, range=bin_range)

    plt.title(f'RoG Density for {protein_name_to_plot}: {force_field}')
    plt.xlabel('Radius of Gyration (nm)')
    plt.ylabel('Density')
    plt.legend()
    plt.grid(True)

    plt.xlim(1.85, 2.20)  # Adjusted x-axis range for RoG
    plt.ylim(0, 40.0)    # Adjusted y-axis range for RoG
    filename = f"RoG_Density_{protein_name_to_plot}_{force_field}.png"
    plt.savefig(filename, dpi=600)
    plt.close()
    print(f"Plot saved as {filename}")
    return filename


def create_rog_collage(image_files, output_filename="RoG_density_collage.png"):
    """Create a collage of RoG density plots."""
    sorted_files = sorted(image_files)

    fig, axes = plt.subplots(6, 3, figsize=(10, 10), dpi=600)  # Adjust grid size as needed
    axes = axes.ravel()

    for idx, image_file in enumerate(sorted_files):
        if idx < len(axes):
            img = imread(image_file)
            axes[idx].imshow(img)
            axes[idx].axis('off')

            # Remove "RoG_Density_" prefix from the title
            title = os.path.splitext(os.path.basename(image_file))[0].replace("RoG_Density_", "")
            axes[idx].set_title(title)

    for idx in range(len(sorted_files), len(axes)):
        axes[idx].axis('off')

    plt.tight_layout()
    plt.savefig(output_filename)
    plt.close()
    print(f"Collage saved as {output_filename}")


def main():
    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only"
    force_fields = {}  # {force_field: {protein_name: combined_data}}
    saved_plots = []

    print(f"Scanning base directory: {base_dir}")

    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file == "RbsB_gyrate.xvg":
                folder_name = os.path.basename(os.path.dirname(root))
                parts = folder_name.rsplit('_', 1)
                if len(parts) != 2:
                    continue
                protein_name, force_field = parts
                filepath = os.path.join(root, file)

                if force_field not in force_fields:
                    force_fields[force_field] = {}

                if protein_name not in force_fields[force_field]:
                    force_fields[force_field][protein_name] = []

                data = load_rog_data(filepath)
                if data is not None:
                    force_fields[force_field][protein_name].append(data)

    for force_field, proteins in force_fields.items():
        for protein_name, data_list in proteins.items():
            if data_list:
                combined_data = np.vstack(data_list)
                force_fields[force_field][protein_name] = combined_data

    for force_field, protein_data in force_fields.items():
        if len(protein_data) == 6:
            plot_file = plot_rog_density_combined(force_field, protein_data)
            if plot_file:
                saved_plots.append(plot_file)

            for protein_name in ['2DRI_withRibose', '2DRI', '1ba2_A', '1ba2_B', '1urp_actual', 'AF']:
                plot_file = plot_rog_density_for_protein(force_field, protein_data, protein_name)
                if plot_file:
                    saved_plots.append(plot_file)

    if saved_plots:
        create_rog_collage(saved_plots)


if __name__ == "__main__":
    main()
