import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
import matplotlib.colors as mcolors


def load_dssp_matrix(file_path):
    try:
        file_content = []
        with open(file_path, 'r') as file:
            # Skip header lines if any
            for line in file:
                if line.startswith('#'):
                    continue
                row = [ord(character) for character in line.rstrip()]
                file_content.append(row)

            dssp_matrix = np.array(file_content)

        return dssp_matrix
    except Exception as e:
        print(f"Error loading DSSP matrix: {e}")
        raise ValueError("Error loading DSSP matrix. Check the file structure.")

def plot_dssp_heatmap(dssp_matrix):
    # Create a heatmap using seaborn
    sns.set()
    plt.figure(figsize=(10, 8))

    # Define colors for P, S, and ~
    colors = ['purple', 'green', 'white']
    # Create a ListedColormap
    cmap = mcolors.ListedColormap(colors)
    dssp_matrix=np.transpose(dssp_matrix)
    sns.heatmap(dssp_matrix, cmap=cmap, cbar=False, xticklabels=True, yticklabels=True)
    plt.ylabel('Residue Number')
    plt.xlabel('Frame Number')
    plt.title('DSSP Heatmap')

    # Add legend with secondary structure types
    legend_labels = {'P': 'κ-helix', 'S': 'bend', '~': 'loop'}
    legend_handles = [plt.Line2D([0], [0], marker='o', color='w', label=f"{label} - {legend_labels[label]}", markerfacecolor=color, markersize=10) for
                      label, color in zip(legend_labels.keys(), colors)]
    plt.legend(handles=legend_handles, title='Label - Secondary Structure Type')

    # # Add custom colorbar tick labels
    # cbar = plt.colorbar()
    # cbar.set_ticks([80, 83, 126])
    # cbar.set_ticklabels(['P', 'S', '~'])

    # Customize ticks and tick labels
    frame_step = 1000
    frame_numbers = range(0, len(dssp_matrix[0]) + 1, frame_step)
    plt.xticks(np.arange(0.5, len(dssp_matrix[0]) + 0.5, frame_step), frame_numbers)
    #plt.yticks(np.arange(0.5, len(dssp_matrix) + 0.5), range(1, len(dssp_matrix) + 1))
    residue_step = 50
    residue_numbers = range(0, len(dssp_matrix), residue_step)
    plt.yticks(np.arange(0.5, len(dssp_matrix) + 0.5, residue_step), residue_numbers)

    plt.show()


if __name__ == "__main__":
    file_path = "/home/akv16273/Desktop/dssp.dat"

    dssp_matrix = load_dssp_matrix(file_path)
    plot_dssp_heatmap(dssp_matrix)
