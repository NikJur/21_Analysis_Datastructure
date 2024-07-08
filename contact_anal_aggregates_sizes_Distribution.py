import os
import numpy as np
import sparse
import yaml
import matplotlib.pyplot as plt

def load_sparse_matrix(filepath):
    """
    Load a sparse matrix from a file.

    Parameters:
    - filepath: str, path to the file containing the sparse matrix

    Returns:
    - np.ndarray, the dense representation of the sparse matrix
    """
    sparse_arr = sparse.load_npz(filepath)
    dense_arr = sparse_arr.todense()
    return dense_arr

# Define a function to perform DFS to find the size of the aggregate
def dfs(matrix, visited, protein_index):
    stack = [protein_index]
    size = 0

    while stack:
        current = stack.pop()
        if not visited[current]:
            visited[current] = True
            size += 1
            # Find neighbors of the current protein
            neighbors = np.nonzero(matrix[current])[0]
            stack.extend(neighbors)
    return size

def find_cluster_sizes_for_frame(binary_matrix, protein_names):
    # Initialize visited array
    visited = np.zeros(len(protein_names), dtype=bool)
    # Find the size of aggregates for each protein
    aggregate_sizes = []
    for protein_index in range(len(protein_names)):
        if not visited[protein_index]:
            aggregate_size = dfs(binary_matrix, visited, protein_index)
            aggregate_sizes.append(aggregate_size)
    return aggregate_sizes

def cluster_size_per_frame_or_all(binary_matrix, protein_names):
    list_of_all_aggregate_sizes = []
    #Iterate over Frames k/3-dim
    for k in range(len(binary_matrix[0, 0, :])):
        # Find cluster sizes using DFS
        cluster_sizes_frame_k = find_cluster_sizes_for_frame(binary_matrix[:, :, k], protein_names)

        # Printing Frames with cluster sizes that changed
        if k ==0:
            print(f"Frame {k + 1}: {cluster_sizes_frame_k}")
        else:
            # Only print new cluster sizes if they differ from the previous list in any way
            if cluster_sizes_frame_k != cluster_sizes_frame_k_minus_1:
                print(f"Frame {k + 1}: {cluster_sizes_frame_k}")
        cluster_sizes_frame_k_minus_1 = cluster_sizes_frame_k

        # Plotting aggregates size distributions
        for element in cluster_sizes_frame_k:
            list_of_all_aggregate_sizes.append(element)
    return list_of_all_aggregate_sizes

def get_protein_names(dir):
    # Read protein names from the YAML file
    with open(os.path.join(dir, "protein_names.yaml"), "r") as f:
        protein_names = yaml.safe_load(f)["chain_labels"]
    return protein_names

def plot_aggregation_distribution(dir, protein_names,y_label):
    list_of_all_lists = []
    # Loop over files in the directory
    for file in os.listdir(dir):
        if file.endswith(".npz"):
            # Load matrix from sparse format
            binary_matrix = load_sparse_matrix(os.path.join(dir, file))
            # Create a list of all entries for that Take_
            list_of_all_aggregate_sizes = cluster_size_per_frame_or_all(binary_matrix, protein_names)
            # Append the list of aggregate sizes to list_of_all_lists ie. a list of all the Take_ lists
            list_of_all_lists.append(list_of_all_aggregate_sizes)

    # Create an array to store aggregate counts for each bin
    max_size = max(max(lst) for lst in list_of_all_lists)+1
    aggregate_counts = np.zeros((len(list_of_all_lists), max_size))
    plt.figure(figsize=(6, 4))

    # Count aggregate sizes for each list and store in aggregate_counts
    for i, aggregate_sizes in enumerate(list_of_all_lists):
        for size in aggregate_sizes:
            aggregate_counts[i, size] += 1

    # Plot histogram where each bin has 5 bars
    bar_width = 0.15  # Width of each bar
    bin_labels = np.arange(max_size)

    for i in range(len(list_of_all_lists)):
        plt.bar(bin_labels + i * bar_width, aggregate_counts[i], width=bar_width, align='center', label=f'Replica {i+1}')

    plt.xlabel('Aggregate Sizes')
    plt.ylabel('Frequency')
    plt.title(f'Aggregate Size Distribution ({y_label[folder]})')
    plt.xticks(bin_labels + bar_width * (len(list_of_all_lists) - 1) / 2, bin_labels)
    plt.ylim(0,2500)
    # plt.legend()
    plt.grid(True)
    plt.show()
    return None


if __name__ == "__main__":
    # List of folders
    folder_paths = [
        "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/",
        "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/",
        "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/",
        "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/",
        "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/",
        "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/"
    ]
    y_label = ["AMBER", "CHARMM", "SIRAH", "M3", "M2", "M2 (PW)"]

    folder = 5   #############################CHANGE WHICH FF folder you want to plot!!!!!!!!!!!!#############################

    dir = folder_paths[folder]
    protein_names = get_protein_names(dir)

    #Functions:
    cluster_size_per_frame_or_all(load_sparse_matrix(os.path.join(dir,"contact_matrix_pep_skip_1_cutoff_5_Take_1"
                                                                      ".npz")), get_protein_names(dir))
    # plot_aggregation_distribution(dir, protein_names, y_label)