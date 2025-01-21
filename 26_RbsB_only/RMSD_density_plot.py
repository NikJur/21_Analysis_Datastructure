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
    """Plot RMSD density for a single force field comparing two structures."""
    if not protein_data:
        print(f"No data found for force field {force_field}. Skipping plot.")
        return

    plt.figure(figsize=(6, 4))
    colors = ['blue', 'red']
    labels = ['Open', 'Closed']

    # Ensure consistent ordering of proteins
    sorted_proteins = sorted(protein_data.keys())  # Sort protein names alphabetically

    for idx, protein_name in enumerate(sorted_proteins):
        combined_data = protein_data[protein_name]
        if combined_data is None:
            print(f"No combined data for protein {protein_name}. Skipping.")
            continue

        rmsd_values = combined_data[:, 1]
        plt.hist(rmsd_values, bins=30, density=True, alpha=0.5, label=f"{protein_name} ({labels[idx]})", color=colors[idx])

    plt.title(f'RMSD Density Comparison: {force_field}')
    plt.xlabel('RMSD (nm)')
    plt.ylabel('Density')
    plt.legend()
    plt.grid(True)
    plt.show()  # Display the plot interactively


def main():
    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only"
    force_fields = {}  # Structure: {force_field: {protein_name: combined_data}}

    print(f"Scanning base directory: {base_dir}")

    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file == "RbsB_rmsd.xvg":
                # Extract protein_name and force_field from folder name
                folder_name = os.path.basename(os.path.dirname(root))
                try:
                    protein_name, force_field = folder_name.rsplit('_', 1)  # Split into protein and force field
                except ValueError:
                    print(f"Skipping folder with invalid naming: {folder_name}")
                    continue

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
        if len(protein_data) == 2:  # Ensure two structures (open/closed) exist
            print(f"Generating plot for force field: {force_field}")
            plot_rmsd_density_combined(force_field, protein_data)
        else:
            print(f"Insufficient data to compare structures for {force_field}. Skipping.")


if __name__ == "__main__":
    main()
