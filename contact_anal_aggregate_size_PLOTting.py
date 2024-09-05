import os
import sparse
import numpy as np
import matplotlib.pyplot as plt
import yaml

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

# List of folders
folder_paths = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/",                                #0
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/",                         #1
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/",                                #2
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/",                       #3
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/",                #4
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/",                    #5
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/5_water_protein_scaling_90/",   #6
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/5_water_protein_scaling_110/"]   #7

dir = folder_paths[7]       #############################CHANGE WHICH FF folder you want to plot!!!!!!!!!!!!#############################

# Create a figure and axis object
plt.figure(figsize=(6, 1))

# Read protein names from the YAML file
with open(os.path.join(dir, "protein_names.yaml"), "r") as f:
    protein_names = yaml.safe_load(f)["chain_labels"]

# Loop over files in the directory
for file in os.listdir(dir):
    if file.endswith(".npz"):
        # Load matrix from sparse format
        sparse_arr_num_neighbours = sparse.load_npz(os.path.join(dir, file))
        np_num_neighbours = sparse_arr_num_neighbours.todense()

        # Binarise matrix (it has number contacts per atom originally)
        binary_matrix = np.sign(np_num_neighbours)

        all_frames_aggregate_size = []
        for i in range(len(binary_matrix[0,0,:])):
            # Initialize visited array
            visited = np.zeros(len(protein_names), dtype=bool)

            # Find the size of aggregates for each protein
            aggregate_sizes = []
            for protein_index in range(len(protein_names)):
                if not visited[protein_index]:
                    aggregate_size = dfs(binary_matrix[:,:,i], visited, protein_index)
                    aggregate_sizes.append(aggregate_size)

            # Get the largest aggregate size
            largest_aggregate_size = max(aggregate_sizes)
            # add it to the list
            all_frames_aggregate_size.append(largest_aggregate_size)

        number_frames = range(len(all_frames_aggregate_size))

        # Plotting
        plt.plot(number_frames, all_frames_aggregate_size, linestyle='-', linewidth=1.0, label="Replicas 1-5")


# plt.xlabel('Time (ns)')
# plt.ylabel('Largest Aggregate Size')
# plt.title('Largest Aggregate Size vs Number of Frames')

# Set ticks on the right side and set custom ticks
plt.yticks([1,3,5,7,9,11,13],["1","","5","","9","","13"])
plt.ylim(0,14)
plt.tick_params(axis='y', direction='inout', labelright=True, labelleft=False, right=True)

# Add grid along the y-axis
plt.grid(axis='y')
plt.grid(True)
# plt.legend(loc='upper center', bbox_to_anchor=(0.5, 1.15), ncol=3)
plt.show()
