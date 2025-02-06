import os
import numpy as np
import matplotlib.pyplot as plt


def load_rmsd_data(filename):
    """Load RMSD data from a file."""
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


def plot_rmsd_density_combined(force_field, protein_data):
    """Plot RMSD density for a single force field comparing 6 structures."""
    if not protein_data:
        print(f"No data found for force field {force_field}. Skipping plot.")
        return

    plt.figure(figsize=(6, 4))
    colors = ['blue', 'red', 'yellow', 'black', 'orange', 'pink']
    labels = ['AF', '2DRI', '2DRI_withRibose', '1ba2_A', '1ba2_B', '1urp_actual']

    # Ensure consistent ordering of proteins
    expected_order = ['AF', '2DRI', '2DRI_withRibose', '1ba2_A', '1ba2_B', '1urp_actual']
    sorted_proteins = [p for p in expected_order if p in protein_data]

    all_rmsd_values = []

    for idx, protein_name in enumerate(sorted_proteins):
        combined_data = protein_data[protein_name]
        if combined_data is None or len(combined_data) == 0:
            print(f"No valid data for protein {protein_name}. Skipping.")
            continue

        rmsd_values = combined_data[:, 1]
        all_rmsd_values.extend(rmsd_values)

        plt.hist(rmsd_values, bins=30, density=True, alpha=0.5, label=f"{protein_name} ({labels[idx]})", color=colors[idx])

    # Define bin range to be consistent across all proteins
    bin_range = (np.min(all_rmsd_values), np.max(all_rmsd_values))

    # Re-plot with consistent range
    plt.hist(all_rmsd_values, bins=30, density=True, alpha=0.5, label="Combined RMSD", color='gray', range=bin_range)

    plt.title(f'RMSD Density Comparison: {force_field}')
    plt.xlabel('RMSD (nm)')
    plt.ylabel('Density')
    plt.legend()
    plt.grid(True)
    plt.savefig(f"RMSD_Density_{force_field}.png", dpi=300)  # Save instead of show
    plt.show()
    plt.close()  # Close the plot


def plot_rmsd_density_for_protein(force_field, protein_data, protein_name_to_plot):
    """Plot RMSD density for a specific protein."""
    if not protein_data or protein_name_to_plot not in protein_data:
        print(f"No data found for {protein_name_to_plot} in force field {force_field}. Skipping plot.")
        return

    plt.figure(figsize=(6, 4))
    color = 'black'
    label = protein_name_to_plot

    # Get the data for the specific protein
    combined_data = protein_data[protein_name_to_plot]
    if combined_data is None or len(combined_data) == 0:
        print(f"No valid data for {protein_name_to_plot}. Skipping.")
        return

    rmsd_values = combined_data[:, 1]

    # Define bin range to be consistent with previous function
    bin_range = (np.min(rmsd_values), np.max(rmsd_values))

    # Plot the histogram
    plt.hist(rmsd_values, bins=30, density=True, alpha=0.7, label=f"{label}", color=color, range=bin_range)

    plt.title(f'RMSD Density for {protein_name_to_plot}: {force_field}')
    plt.xlabel('RMSD (nm)')
    plt.ylabel('Density')
    plt.legend()
    plt.grid(True)
    plt.savefig(f"RMSD_Density_{protein_name_to_plot}_{force_field}.png", dpi=300)  # Save instead of show
    plt.show()
    plt.close()  # Close the plot

def main():
    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only"
    force_fields = {}  # Structure: {force_field: {protein_name: combined_data}}

    print(f"Scanning base directory: {base_dir}")

    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file == "RbsB_rmsd.xvg":
                # Extract protein_name and force_field from folder name
                folder_name = os.path.basename(os.path.dirname(root))
                parts = folder_name.rsplit('_', 1)  # Split into protein and force field
                if len(parts) != 2:
                    print(f"Skipping folder with invalid naming: {folder_name}")
                    continue
                protein_name, force_field = parts
                print(f"Protein name = {protein_name}")
                print(f"Force Field = {force_field}")

                filepath = os.path.join(root, file)

                if force_field not in force_fields:
                    force_fields[force_field] = {}

                if protein_name not in force_fields[force_field]:
                    force_fields[force_field][protein_name] = []

                print(f"Processing file: {filepath}")
                data = load_rmsd_data(filepath)
                if data is not None:
                    force_fields[force_field][protein_name].append(data)

    print("Combining data for each protein...")
    for force_field, proteins in force_fields.items():
        for protein_name, data_list in proteins.items():
            if data_list:
                combined_data = np.vstack(data_list)  # Combine all Takes
                force_fields[force_field][protein_name] = combined_data
                print(f"Combined data for {protein_name} in {force_field}: {combined_data.shape}")
            else:
                print(f"No data found for {protein_name} in {force_field}. Skipping.")

    print("Generating plots for each force field...")
    for force_field, protein_data in force_fields.items():
        if len(protein_data) == 6:  # Ensure 6 structures exist
            print(f"Generating plot for force field: {force_field}")
            plot_rmsd_density_combined(force_field, protein_data)
            plot_rmsd_density_for_protein(force_field, protein_data, '2DRI_withRibose')
            plot_rmsd_density_for_protein(force_field, protein_data, '2DRI')
            plot_rmsd_density_for_protein(force_field, protein_data, '1ba2_A')
            plot_rmsd_density_for_protein(force_field, protein_data, '1ba2_B')
            plot_rmsd_density_for_protein(force_field, protein_data, '1urp_actual')

        else:
            print(f"Insufficient data to compare structures for {force_field}. Skipping.")


if __name__ == "__main__":
    main()
