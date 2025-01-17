import matplotlib.pyplot as plt
import numpy as np
import os

def plot_cummulative_variance_of_eigenvectors(file_path, save_fig=False, save_name=None, save_dir=None):
    """Plots the cumulative variance covered by the eigenvectors."""
    # Load the eigenvalues from the provided file
    with open(file_path, 'r') as file:
        lines = file.readlines()

    # Extract eigenvalues, skipping comment lines that start with "@" or "#"
    eigenvalues = []
    for line in lines:
        if not line.startswith(('@', '#')):
            eigenvalues.append(float(line.split()[1]))

    # Calculate the cumulative proportion of variance
    eigenvalues = np.array(eigenvalues)
    total_variance = np.sum(eigenvalues)
    proportion_variance = (eigenvalues / total_variance) * 100
    cumulative_variance = np.cumsum(proportion_variance)

    # Plot the cumulative proportion of variance
    plt.figure(figsize=(6, 4))
    plt.plot(range(1, 201), cumulative_variance[:200])
    plt.xlabel('eigenvector')
    plt.ylabel('cumulative proportion of variance / %')
    plt.title('Cumulative Proportion of Variance by Eigenvector')
    plt.grid(True)

    if save_fig:
        if save_name is None:
            save_name = "cumulative_variance_plot.png"
        if save_dir is not None:
            save_path = os.path.join(save_dir, save_name)
        else:
            save_path = save_name
        plt.savefig(save_path)
        plt.close()

    else:
        # Print the variance covered by the first two and first ten eigenvectors
        first_two_coverage = cumulative_variance[1]
        first_ten_coverage = cumulative_variance[9]
        print(f"Cumulative variance covered by the first two eigenvectors: {first_two_coverage:.2f}%")
        print(f"Cumulative variance covered by the first ten eigenvectors: {first_ten_coverage:.2f}%")
        plt.show()
    return None


# Function to read eigenvalues from a file
def read_eigenvalues(filepath):
    """Read eigenvalues from a file, skipping comment lines."""
    with open(filepath, 'r') as file:
        lines = file.readlines()
    eigenvalues = [float(line.split()[1]) for line in lines if not line.startswith(('@', '#'))]
    return np.array(eigenvalues)

# Function to calculate cumulative variance covered by the first two eigenvectors
def calculate_cumulative_variance(eigenvalues):
    """Calculate the cumulative variance covered by the first two eigenvectors."""
    total_variance = np.sum(eigenvalues)
    proportion_variance = (eigenvalues / total_variance) * 100
    cumulative_variance = np.cumsum(proportion_variance)
    return cumulative_variance[1]

def print_cummulative_var_of_first_2_eigenvectors(base_dir, filenames):
    """Print the cumulative variance covered by the first two eigenvectors for each file."""
    # Iterate through each folder and process the files
    for folder_name in os.listdir(base_dir):
        folder_path = os.path.join(base_dir, folder_name)
        if os.path.isdir(folder_path):
            print(f'Folder: {folder_name}')
            for filename in filenames:
                filepath = os.path.join(folder_path, filename)
                if os.path.isfile(filepath):
                    eigenvalues = read_eigenvalues(filepath)
                    first_two_coverage = calculate_cumulative_variance(eigenvalues)
                    print(f'  {filename}: {first_two_coverage:.2f}% cumulative variance covered by first two eigenvectors')
                else:
                    print(f'  {filename}: File not found')
    return None

def save_plot_for_each_forcefield_and_folder(base_dir, filenames):
    """Saves the cumulative variance covered by the first two eigenvectors for each file plot in PCA for each force field and protein."""
    # Iterate through each folder and process the files
    for folder_name in os.listdir(base_dir):
        folder_path = os.path.join(base_dir, folder_name)
        if os.path.isdir(folder_path):
            print(f'Folder: {folder_name} in process')
            for filename in filenames:
                filepath = os.path.join(folder_path, filename)
                if os.path.isfile(filepath):
                    save_name = f"{folder_name}_{filename}.png"
                    plot_cummulative_variance_of_eigenvectors(filepath, save_fig=True, save_name=save_name, save_dir=base_dir)
                else:
                    print(f'  {filename}: File not found')
    return None

# Example usage
if __name__ == "__main__":
    file_path = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/AMBER/RbsB_eigenval.xvg'
    plot_cummulative_variance_of_eigenvectors(file_path, save_fig=False, save_name="delete", save_dir="/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/")

    base_dir = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/'
    filenames = ['RbsB_eigenval.xvg', 'SpeA_eigenval.xvg', 'FkpA_eigenval.xvg']
    print_cummulative_var_of_first_2_eigenvectors(base_dir, filenames)

#Ignore this because I automated the wrong script: (technically works, never tested)
    # save_plot_for_each_forcefield_and_folder(base_dir, filenames)