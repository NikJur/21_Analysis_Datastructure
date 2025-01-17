import os
import sparse
import numpy as np
import matplotlib.pyplot as plt
import yaml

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

dir = folder_paths[0]          #############################CHANGE WHICH FF folder you want to plot!!!!!!!!!!!!#############################

# Read protein names from the YAML file
with open(os.path.join(dir, "protein_names.yaml"), "r") as f:
    protein_names = yaml.safe_load(f)["chain_labels"]

# Define the proteins to plot
proteins_to_plot = ["SpeA", "RbsB", "FkpA"]
# Create a dictionary to map protein names to colors
protein_colors = {"FkpA": "red", "SpeA": "green", "RbsB": "blue"}

# Create a figure and axis object
plt.figure(figsize=(6, 1))

i = 0
# Loop over files in the directory
for file in os.listdir(dir):
    if file.endswith(".npz"):
        # Load matrix from sparse format
        sparse_arr_num_neighbours = sparse.load_npz(os.path.join(dir, file))
        np_num_neighbours = sparse_arr_num_neighbours.todense()

        # Binarise matrix (it has number contacts per atom originally)
        binary_matrix = np.sign(np_num_neighbours)

        # Sum along the second dimension (axis=1) to get the number of contacts per protein per frame
        contacts_per_protein_per_frame = np.sum(binary_matrix, axis=1)
        # print("Shape of contacts_per_protein_per_frame:", contacts_per_protein_per_frame.shape)

        if i==0:
            contacts_per_protein_per_frame_across_takes = contacts_per_protein_per_frame
        else:
            contacts_per_protein_per_frame_across_takes += contacts_per_protein_per_frame
        i += 1

        # # Plot the number of contacts against time for each protein
        # for label, name in protein_names.items():
        #     if name in proteins_to_plot:
        #         plt.plot(contacts_per_protein_per_frame[ord(label) - 65], label=f'{name}')

# Count the number of .npz files
num_npz_files = sum(1 for file in os.listdir(dir) if file.endswith(".npz"))

# Average the contacts_per_protein_all_takes by the number of npz files
average_contacts_per_protein = contacts_per_protein_per_frame_across_takes / num_npz_files


for label, name in protein_names.items():
    if name in proteins_to_plot:
        plt.plot(average_contacts_per_protein[ord(label) - 65], label=f'{name}', color=protein_colors.get(name))

        # Calculate mean and standard deviation over all frames
        mean_contacts = np.mean(average_contacts_per_protein[ord(label) - 65])
        std_contacts = np.std(average_contacts_per_protein[ord(label) - 65])

        print(f'Mean contacts for {name}: {mean_contacts:.2f}')
        print(f'SD contacts for {name}: {std_contacts:.2f}')

# Add labels and legend
# plt.xlabel('Time (ns)')

# Set ticks on the right side and set custom ticks  ###########7 for AMBER ### 6 for rest##########
plt.yticks([0, 2, 4, 6])
plt.ylim(0,7)
plt.tick_params(axis='y', direction='inout', labelright=True, labelleft=False, right=True)

# Add grid along the y-axis
plt.grid(axis='y')

# plt.legend()

# Show the plot
plt.show()