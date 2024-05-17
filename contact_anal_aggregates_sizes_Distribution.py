import os
import numpy as np
import sparse
import yaml
from igraph import Graph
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


# Path to the sparse matrix file
dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/contact_matrix_pep_skip_1_cutoff_5_Take_1.npz"

# Read protein names from the YAML file
with open(os.path.join("/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/", "protein_names.yaml"), "r") as f:
    protein_names = yaml.safe_load(f)["chain_labels"]

# Load matrix from sparse format
binary_matrix = load_sparse_matrix(dir)

#Iterate over Frames k/3-dim
for k in range(len(binary_matrix[0, 0, :])):
    # Find cluster sizes using DFS
    cluster_sizes_frame_k = find_cluster_sizes_for_frame(binary_matrix[:, :, k], protein_names)

    print(f"Frame {k + 1}: {cluster_sizes_frame_k}")



