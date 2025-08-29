import os
import sparse
import numpy as np
import matplotlib.pyplot as plt
import yaml

# --- Configuration ---

# List of all 6 folders to process (3 atomistic + 3 coarse-grained)
folder_paths = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/"
]

# Labels for the subplot titles corresponding to the folder paths
y_labels = ["AMBER", "CHARMM", "SIRAH hybrid", "Martini 3", "Martini 2", "Martini 2 PW"]

# The specific protein you want to plot
PROTEIN_TO_PLOT = "FkpA"

# Set the total simulation time for one replica in microseconds (µs).
# Adjust this value if your simulation time is different.
TOTAL_SIMULATION_TIME_US = 1.0

# --- Script ---

def plot_protein_contacts():
    """
    Generates and saves a 2x3 grid of plots showing protein contact counts over time.

    This function processes data from multiple simulation directories, each representing
    a different force field. For a specified protein (RbsB), it reads contact data
    from sparse matrix files (.npz), calculates the number of contacts per frame for
    multiple replicas, and plots them. It also calculates and plots the mean number
    of contacts across all replicas for each force field.
    """
    # Create a figure and a set of subplots in a 2x3 grid.
    # The figure size is adjusted for the new layout.
    fig, axes = plt.subplots(2, 3, figsize=(14, 8), sharey=False, dpi=600)
    axes = axes.flatten()  # Flatten the 2D array of axes for easy iteration

    # Loop over each specified folder and its corresponding subplot axis
    for i, (dir_path, ff_label) in enumerate(zip(folder_paths, y_labels)):
        ax = axes[i]
        print(f"Processing folder: {dir_path}")

        # Store data from all replicas to calculate mean and std dev
        all_replica_contacts = []
        time_axis = None

        try:
            # Read protein names from the YAML file in the current directory
            yaml_path = os.path.join(dir_path, "protein_names.yaml")
            with open(yaml_path, "r") as f:
                protein_names = yaml.safe_load(f)["chain_labels"]

            # Find the chain label (e.g., 'A', 'B') for the protein we want to plot
            rbsb_label = None
            for label, name in protein_names.items():
                if name == PROTEIN_TO_PLOT:
                    rbsb_label = label
                    break

            if rbsb_label is None:
                print(
                    f"Warning: '{PROTEIN_TO_PLOT}' not found in {yaml_path}. Skipping folder.")
                continue

            # Convert the chain label character to a numerical index (A=0, B=1, etc.)
            rbsb_index = ord(rbsb_label) - 65

            # Get a sorted list of replica files to ensure consistent plotting
            npz_files = sorted([f for f in os.listdir(dir_path) if f.endswith(".npz")])

            if not npz_files:
                print(f"Warning: No .npz files found in {dir_path}.")
                continue

            # Loop over each replica file in the directory
            for file in npz_files:
                print(f"  - Loading replica: {file}")

                # Load matrix from sparse format
                sparse_arr = sparse.load_npz(os.path.join(dir_path, file))
                np_dense_arr = sparse_arr.todense()

                # Binarise matrix (1 if any contact, 0 otherwise)
                binary_matrix = np.sign(np_dense_arr)

                # Sum along the second dimension to get contacts per protein per frame
                contacts_per_protein_per_frame = np.sum(binary_matrix, axis=1)

                # Extract the contact data for only the RbsB protein
                rbsb_contacts = contacts_per_protein_per_frame[rbsb_index]
                all_replica_contacts.append(rbsb_contacts)

                # Create the time axis in microseconds (only needs to be done once)
                if time_axis is None:
                    num_frames = len(rbsb_contacts)
                    time_axis = np.linspace(0, TOTAL_SIMULATION_TIME_US, num_frames)

                # Plot the number of contacts for this replica against time
                ax.plot(time_axis, rbsb_contacts, alpha=0.6) # Added alpha for better visibility

            # --- Calculate and Plot Average Line ---
            if time_axis is not None and len(all_replica_contacts) > 1:
                mean_contacts = np.mean(all_replica_contacts, axis=0)
                # Plot the average line on top, make it stand out
                ax.plot(time_axis, mean_contacts, color='black', linewidth=1.0, zorder=5)

        except FileNotFoundError:
            print(f"Warning: Could not find 'protein_names.yaml' in {dir_path}. Skipping.")
            continue
        except Exception as e:
            print(f"An error occurred while processing {dir_path}: {e}")
            continue

        # --- Subplot Customization ---
        # Set the force field label as the title for each subplot
        ax.set_title(" ", fontsize=24, fontweight='bold')

        # Set the y-axis label for each subplot
        ax.set_ylabel("Number of Contacts", fontsize=22)

        # Set the x-axis label for each subplot
        ax.set_xlabel('Time (µs)', fontsize=22)

        # Set tick label sizes
        ax.tick_params(axis='y', labelsize=20)
        ax.tick_params(axis='x', labelsize=20)

        # Add grid along the y-axis for better readability
        ax.grid(axis='y', linestyle='--', alpha=0.7)

        # Set y-axis limits
        ax.set_ylim(0, 8)
        if PROTEIN_TO_PLOT=="SpeA" or "FkpA":
            ax.set_ylim(0,10)

        # Set x-axis limits to give some padding
        ax.set_xlim(-0.05, TOTAL_SIMULATION_TIME_US + 0.05)

        # Set specific ticks for x and y axes
        ax.set_xticks(np.arange(0, TOTAL_SIMULATION_TIME_US + 0.1, 0.2))
        ax.set_yticks(np.arange(0, 9, 1))
        if PROTEIN_TO_PLOT=="SpeA" or "FkpA":
            ax.set_yticks(np.arange(0, 11, 1))

    # --- Final Figure Customization ---
    # Adjust layout to prevent labels from overlapping
    plt.tight_layout(pad=3.0) # Added padding

    # --- Save and Show Plot ---
    # Save the plot as a PNG file
    output_filename = f"{PROTEIN_TO_PLOT}_contacts_plot_6FFs.png"
    plt.savefig(output_filename, format="png", bbox_inches='tight')
    print(f"Plot saved to {output_filename}")


if __name__ == '__main__':
    plot_protein_contacts()