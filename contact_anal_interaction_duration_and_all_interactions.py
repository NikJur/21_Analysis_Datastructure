import os
import sparse
import numpy as np
import matplotlib.pyplot as plt
import yaml

y_label = ["AMBER", "CHARMM", "SIRAH", "M3", "M2", "M2 (PW)"]
colours = ['blue','orange','green','red','purple','brown']

# List of folders
folder_paths = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/"
]

def plot_interaction_duration(folder_paths, y_label):
    interaction_durations = {}

    for folder in range(len(folder_paths)):
        dir = folder_paths[folder]

        # Initialize list to store interaction durations for the current folder
        interaction_durations[folder] = []

        # Loop over files in the directory
        for file in os.listdir(dir):
            if file.endswith(".npz"):
                # Load matrix from sparse format
                sparse_arr_num_neighbours = sparse.load_npz(os.path.join(dir, file))
                np_num_neighbours = sparse_arr_num_neighbours.todense()

                # Binarise matrix (it has number contacts per atom originally)
                binary_matrix = np.sign(np_num_neighbours)


                # Iterate through the 13x13 interaction matrix with z dimension of 1000 frames
                for i in range(binary_matrix.shape[0]):
                    for j in range(i+1, binary_matrix.shape[1]):  # Only need to check upper triangular matrix
                        interaction = 0
                        for k in range(binary_matrix.shape[2]-1):
                            if binary_matrix[i,j, k] == 1:
                                interaction += 1
                            else:
                                if interaction != 0:
                                    interaction_durations[folder].append(interaction)
                                    interaction = 0
                        if binary_matrix[i,j, binary_matrix.shape[2]-1] == 1:
                            interaction +=1
                        if interaction != 0:
                            interaction_durations[folder].append(interaction)

    # Plot histogram of interaction durations for all folders
    plt.figure(figsize=(6, 4))
    for folder in range(len(folder_paths)):
        plt.hist(interaction_durations[folder], bins=50, alpha=0.5, label=y_label[folder])

    plt.xlabel('Interaction Duration (frames)')
    plt.ylabel('Frequency')
    plt.title('Histogram of Protein Interaction Durations')
    plt.grid(True)
    plt.legend()
    plt.show()
    return None


# Color palette for use in plotting functions.
COLORS = {
    'AMBER': 'olive',
    'CHARMM': 'cyan',
    'SIRAH': 'brown',  # Corrected key
    'M3': 'magenta',
    'M2': 'orange',
    'M2 (PW)': 'blue'
}


def plot_all_interactions_numbers(folder_paths, y_label):
    """
    Processes and plots the total number of protein-protein interactions over time from simulation data.

    This function iterates through specified folders, each containing simulation trajectory data
    stored in sparse .npz format. For each folder, it calculates the average number of
    pairwise protein interactions per frame across all simulation runs. It then plots these
    time series on a single graph, calculates, and prints the mean and standard deviation for each.

    Args:
        folder_paths (list): A list of string paths to the directories containing the .npz files.
        y_label (list): A list of strings used as labels for each corresponding data series in the plot legend.
                        These labels must be keys in the global COLORS dictionary.

    Returns:
        None: The function generates and displays a matplotlib plot and does not return any value.
    """
    plt.figure(figsize=(6, 4))

    for folder in range(len(folder_paths)):
        dir_path = folder_paths[folder]

        i = 0
        for file in os.listdir(dir_path):
            if file.endswith(".npz"):
                file_path = os.path.join(dir_path, file)
                sparse_arr_num_neighbours = sparse.load_npz(file_path)
                np_num_neighbours = sparse_arr_num_neighbours.todense()

                binary_matrix = np.sign(np_num_neighbours)
                contacts_per_frame_prelim = np.sum(binary_matrix, axis=1)
                contacts_per_frame = np.sum(contacts_per_frame_prelim, axis=0) / 2

                if i == 0:
                    contacts_per_frame_across_takes = contacts_per_frame
                else:
                    contacts_per_frame_across_takes += contacts_per_frame
                i += 1

        num_npz_files = sum(1 for file in os.listdir(dir_path) if file.endswith(".npz"))
        average_contacts_per_frame = contacts_per_frame_across_takes / num_npz_files

        mean_contacts = np.mean(average_contacts_per_frame)
        std_contacts = np.std(average_contacts_per_frame)

        print(f'Mean contacts for {y_label[folder]}: {mean_contacts:.2f}')
        print(f'SD contacts for {y_label[folder]}: {std_contacts:.2f}')

        # --- MODIFICATION START ---

        # 1. Create a time array based on the number of frames.
        num_frames = len(average_contacts_per_frame)

        # 2. Convert time from nanoseconds to microseconds (1 µs = 1000 ns).
        time_microseconds = np.arange(num_frames) / 1000.0

        linestyle = '-' if folder < 3 else '--'

        # 3. Plot the interaction data against the new time axis in microseconds.
        plt.plot(time_microseconds, average_contacts_per_frame, label=y_label[folder], color=COLORS[y_label[folder]],
                 linestyle=linestyle)

        # --- MODIFICATION END ---

    # 4. Update the x-axis label to reflect the new units.
    plt.xlabel('Time ($\\mu$s)')
    plt.ylabel('Number of Protein Interactions')
    # plt.title('Count of all Protein Interactions')
    plt.grid(True)
    # plt.legend(ncol=2)
    plt.show()

    return None


def Total_number_of_nanoseconds_spent_interacting(folder_paths, y_label, colors):
    # Initialize a figure and axis
    plt.figure(figsize=(10, 6))
    ax = plt.subplot(111)

    # create matrix for proteins
    results_for_protein = np.zeros((6,13))

    results = {}  # Store results for each protein
    # plt.figure(figsize=(6,4))
    for folder in range(len(folder_paths)):
        dir = folder_paths[folder]

        i = 0
        # Loop over files in the directory
        for file in os.listdir(dir):
            if file.endswith(".npz"):
                # Load matrix from sparse format
                sparse_arr_num_neighbours = sparse.load_npz(os.path.join(dir, file))
                np_num_neighbours = sparse_arr_num_neighbours.todense()

                # Binarise matrix (it has number contacts per atom originally)
                binary_matrix = np.sign(np_num_neighbours)

                # sum long the third dimension (axis=2) to get ns-interactions over simulation time
                # Sum along the second dimension (axis=1) to get the number of contacts per protein
                contacts_per_frame_prelim = np.sum(binary_matrix, axis=2)
                contact_duration_per_protein = np.sum(contacts_per_frame_prelim, axis=1)

                if i == 0:
                    contacts_per_protein_across_takes = contact_duration_per_protein
                else:
                    contacts_per_protein_across_takes += contact_duration_per_protein
                i += 1

        # Count the number of .npz files
        num_npz_files = sum(1 for file in os.listdir(dir) if file.endswith(".npz"))

        # Average the contacts_per_protein_all_takes by the number of npz files
        average_contacts_per_protein = contacts_per_protein_across_takes / num_npz_files

        # Read protein names from the YAML file
        print("Force Field:", y_label[folder])

        with open(os.path.join(dir, "protein_names.yaml"), "r") as g:
            protein_names_mapping = yaml.safe_load(g)["chain_labels"]
        with open(os.path.join(dir, "protein_names.yaml"), "r") as f:
            protein_names = [protein_names_mapping[label] for label in yaml.safe_load(f)["chain_labels"]]

        # Store the results with protein labels
        for i, name in enumerate(protein_names):
            results[name] = average_contacts_per_protein[i]

        # Sort results dictionary by values in descending order
        sorted_results = dict(sorted(results.items(), key=lambda item: item[1], reverse=True))
        print(sorted_results)

        # sort by alphabetical name
        alph_sorted_results = dict(sorted(results.items(), key=lambda item: item[0]))

        # Fill results_for_protein with entries from alph_sorted_results
        for i, (protein, value) in enumerate(alph_sorted_results.items()):
            results_for_protein[folder, i] = value

        protein_name_list = []
        for i, (protein, value) in enumerate(alph_sorted_results.items()):
            protein_name_list.append(protein)

        # Define the desired order of proteins based on AMBER descending order
        desired_order = ['OpgG', 'SpeA', 'FkpA', 'MalE', 'GlpQ', 'TolB', 'RbsB', 'MglB', 'Ecotin', 'GlnH', 'NDPK', 'YgiW', 'Tpx']

        # Sort protein_name_list based on the desired order
        sorted_protein_name_list = sorted(protein_name_list, key=lambda x: desired_order.index(x))

    # Plot the results for each protein
    width = 0.1  # Width of each bar
    for folder in range(6):  # Iterate over the rows (folders) of the matrix
        ax.bar(np.arange(13) + folder * width,
               [results_for_protein[folder, protein_name_list.index(protein)] for protein in sorted_protein_name_list],
               width, color=colors[folder],
               label=y_label[folder])

    # Set labels and title
    ax.set_xlabel('Proteins')
    ax.set_ylabel('Cumulative time (ns)')
    ax.set_title('Sum (number of interactions x duration)')

    # Set x-axis ticks and labels
    ax.set_xticks(np.arange(13) + width * 2.5)  # Centering the ticks for each protein
    ax.set_xticklabels([desired_order[i] for i in range(13)])

    # Make 'SpeA' and 'FkpA' labels bold
    for label in ax.get_xticklabels():
        if label.get_text() in ['SpeA', 'FkpA']:
            label.set_fontweight('bold')

    # Add legend
    ax.legend()

    # Show plot
    plt.tight_layout()
    plt.show()
    return None

def most_popular_protein_pair_interactions_by_interactionduration(folder_paths, n, y_label, colours):
    """
    This function calculates and plots the most popular protein pair interactions based on interaction duration.

    It processes .npz files in specified folders, calculates the mean and standard deviation of interaction durations,
    identifies the top 'n' interactions, and plots them as a bar chart with error bars. The y-axis is
    represented in microseconds.

    Args:
        folder_paths (list): A list of paths to the folders containing the data.
        n (int): The number of top interactions to display.
        y_label (list): A list of labels for the y-axis of the plots, corresponding to each folder.
        colours (list): A list of colours for the bars in the plots.
    """
    for folder in range(len(folder_paths)):
        # Initialize an empty list to store matrices for each file
        matrices = []
        dir = folder_paths[folder]

        i = 0
        # Loop over files in the directory
        for file in os.listdir(dir):
            if file.endswith(".npz"):
                # Load matrix from sparse format
                sparse_arr_num_neighbours = sparse.load_npz(os.path.join(dir, file))
                np_num_neighbours = sparse_arr_num_neighbours.todense()

                # Binarise matrix (it has number contacts per atom originally)
                binary_matrix = np.sign(np_num_neighbours)

                # Sum along the third dimension (axis=2) to get the duration of contacts per pairwise protein
                contacts_pair_interaction_duration = np.sum(binary_matrix, axis=2)

                # Append the matrix to the list
                matrices.append(contacts_pair_interaction_duration)

        # Calculate mean and standard deviation
        mean_matrix = np.mean(matrices, axis=0)
        std_matrix = np.std(matrices, axis=0)

        # Get the upper triangular part of the matrix
        upper_triangle = np.triu(mean_matrix, k=1)
        upper_std = np.triu(std_matrix, k=1)

        # Get indices of the top n values
        flat_indices = np.argsort(upper_triangle, axis=None)[-n:]
        i_indices, j_indices = np.unravel_index(flat_indices, upper_triangle.shape)

        # Load protein names mapping
        with open(os.path.join(dir, "protein_names.yaml"), "r") as g:
            protein_names_mapping = yaml.safe_load(g)["chain_labels"]

        print(f"Top {n} values for folder {y_label[folder]} (in nanoseconds):")
        for i in range(n):
            # Get protein names corresponding to the indices
            protein_i = protein_names_mapping[chr(ord('A') + i_indices[i])]
            protein_j = protein_names_mapping[chr(ord('A') + j_indices[i])]
            print(
                f"Value: {upper_triangle[i_indices[i], j_indices[i]]}, Index: ({i_indices[i]}, {j_indices[i]}) = ({protein_i}, {protein_j})")

        # Extract top values and corresponding standard deviations
        top_values_ns = upper_triangle[i_indices, j_indices]
        corresponding_std_ns = upper_std[i_indices, j_indices]

        # Sort top values and corresponding indices in descending order
        # This is important to ensure the bar labels match the bar heights
        sorted_indices = np.argsort(top_values_ns)[::-1]
        top_values_ns = top_values_ns[sorted_indices]
        corresponding_std_ns = corresponding_std_ns[sorted_indices]
        i_indices_sorted = i_indices[sorted_indices]
        j_indices_sorted = j_indices[sorted_indices]

        # --- MODIFICATION: Convert units from nanoseconds to microseconds ---
        # Divide by 1000 to convert from nanoseconds (ns) to microseconds (µs)
        top_values_us = top_values_ns / 1000.0
        corresponding_std_us = corresponding_std_ns / 1000.0

        # --- PLOTTING ---
        plt.figure(figsize=(6, 3))
        plt.bar(range(n), top_values_us, yerr=corresponding_std_us, align='center', alpha=0.7, capsize=5, color=colours[folder])
        plt.xlabel('Interaction Pair')

        # --- MODIFICATION: Update Y-axis label to microseconds ---
        plt.ylabel('Interaction Time (µs)')
        plt.title('Top {} Pairwise Interaction Times for {}'.format(n, y_label[folder]))

        # Get protein names corresponding to the *sorted* indices for correct labeling
        xtick_labels = ['({}, {})'.format(protein_names_mapping[chr(ord('A') + i_indices_sorted[i])],
                                           protein_names_mapping[chr(ord('A') + j_indices_sorted[i])]) for i in range(n)]
        plt.xticks(range(n), xtick_labels, rotation=45, ha='right')

        # --- MODIFICATION: Update Y-axis limits and ticks for microseconds scale ---
        # Original limits were [0, 1300] ns, which is [0, 1.3] µs
        # Original ticks were [0, 400, 800, 1200] ns, which is [0, 0.4, 0.8, 1.2] µs
        plt.ylim([0, 1.3])
        plt.yticks([0, 0.4, 0.8, 1.2])

        plt.tight_layout()
        plt.show()

    return None

if __name__ == "__main__":
    # plot_interaction_duration(folder_paths, y_label)
    plot_all_interactions_numbers(folder_paths, y_label)
    # Total_number_of_nanoseconds_spent_interacting(folder_paths, y_label, colors=colours)
    # most_popular_protein_pair_interactions_by_interactionduration(folder_paths,10, y_label, colours)