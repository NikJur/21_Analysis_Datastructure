import seaborn as sns
import matplotlib.pyplot as plt

def load_dssp_matrix(file_path):
    with open(file_path, 'r') as file:
        # Skip header lines if any
        for line in file:
            if line.startswith('#'):
                continue
            break

        # Load data into a matrix
        dssp_matrix = [list(line.split()[2]) for line in file]

    return dssp_matrix

def plot_dssp_heatmap(dssp_matrix):
    # Create a heatmap using seaborn
    sns.set()
    plt.figure(figsize=(10, 8))
    sns.heatmap(dssp_matrix, cmap="viridis", cbar=False, xticklabels=False)
    plt.xlabel('Residue Number')
    plt.ylabel('Frame Number')
    plt.title('DSSP Heatmap')
    plt.show()

if __name__ == "__main__":
    file_path = "/home/akv16273/Desktop/dssp.dat"

    try:
        dssp_matrix = load_dssp_matrix(file_path)
        plot_dssp_heatmap(dssp_matrix)
    except FileNotFoundError:
        print(f"Error: File '{file_path}' not found.")
    except Exception as e:
        print(f"An error occurred: {e}")