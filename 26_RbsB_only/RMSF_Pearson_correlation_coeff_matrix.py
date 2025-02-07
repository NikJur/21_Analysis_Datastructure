import os
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import pearsonr


def load_rmsf_data(filename):
    """Load RMSF data from a file."""
    try:
        data = []
        with open(filename, 'r') as file:
            for line in file:
                if line.startswith(('@', '#')):  # Skip header lines
                    continue
                values = list(map(float, line.split()))
                data.append(values)
        return np.array(data)[:, 1]  # Return only the RMSF values (second column)
    except Exception as e:
        print(f"Error reading file {filename}: {e}")
        return None


def combine_takes(base_dir, protein_force_field):
    """Combine RMSF data from all 'Take_X' directories for a single protein-force field."""
    combined_data = []
    for take in range(1, 6):  # Take_1 to Take_5
        take_dir = os.path.join(base_dir, protein_force_field, f"Take_{take}")
        rmsf_file = os.path.join(take_dir, "RbsB_rmsf.xvg")
        if os.path.exists(rmsf_file):
            data = load_rmsf_data(rmsf_file)
            if data is not None:
                combined_data.append(data)
    if combined_data:
        return np.mean(combined_data, axis=0)  # Average the RMSF data across Takes
    else:
        return None


def compute_correlation_matrix(data_dict):
    """Compute the Pearson correlation matrix for a dictionary of RMSF data."""
    labels = list(data_dict.keys())
    num_files = len(labels)
    correlation_matrix = np.zeros((num_files, num_files))

    for i in range(num_files):
        for j in range(num_files):
            if i == j:
                correlation_matrix[i, j] = 1.0  # Diagonal
            else:
                # Compute Pearson correlation coefficient
                corr, _ = pearsonr(data_dict[labels[i]], data_dict[labels[j]])
                correlation_matrix[i, j] = corr

    return labels, correlation_matrix


def plot_correlation_matrix(labels, correlation_matrix, order="sorted", output_filename="RMSF_correlation_matrix.png"):
    """
    Plot and save the Pearson correlation matrix as a heatmap.
    `order` can be:
        - "sorted": Sorted by highest correlation in the first row
        - "alphabetical": Sorted alphabetically by label name
    """
    if order == "sorted":
        sorted_indices = np.argsort(correlation_matrix[0])[::-1]  # Sort by highest correlation in first row
    elif order == "alphabetical":
        sorted_indices = np.argsort(labels)  # Sort by alphabetical order of labels
    else:
        raise ValueError("Invalid order parameter. Use 'sorted' or 'alphabetical'.")

    sorted_labels = [labels[i] for i in sorted_indices]
    sorted_correlation_matrix = correlation_matrix[sorted_indices][:, sorted_indices]

    plt.figure(figsize=(10, 8))
    sns.heatmap(
        sorted_correlation_matrix,
        xticklabels=sorted_labels,
        yticklabels=sorted_labels,
        annot=True,
        cmap='Blues',
        fmt=".2f",
        square=True,
        cbar_kws={"label": "Pearson Correlation Coefficient"}
    )
    plt.title(f"Pearson Correlation Coefficients Between RMSF Profiles ({order.capitalize()})")
    plt.tight_layout()
    plt.savefig(output_filename)
    plt.show()
    print(f"Correlation matrix saved as {output_filename}")


def main():
    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only"
    rmsf_data = {}

    print(f"Scanning base directory: {base_dir}")

    # Traverse the directory structure
    for protein_force_field in os.listdir(base_dir):
        protein_force_field_dir = os.path.join(base_dir, protein_force_field)
        if os.path.isdir(protein_force_field_dir):  # Ensure it's a directory
            print(f"Processing: {protein_force_field}")
            combined_data = combine_takes(base_dir, protein_force_field)
            if combined_data is not None:
                rmsf_data[protein_force_field] = combined_data

    if not rmsf_data:
        print("No RMSF data found. Exiting.")
        return

    # Compute the Pearson correlation matrix
    labels, correlation_matrix = compute_correlation_matrix(rmsf_data)

    # Plot both heatmaps
    plot_correlation_matrix(labels, correlation_matrix, order="sorted", output_filename="RMSF_correlation_matrix_sorted.png")
    plot_correlation_matrix(labels, correlation_matrix, order="alphabetical", output_filename="RMSF_correlation_matrix_alphabetical.png")


if __name__ == "__main__":
    main()
