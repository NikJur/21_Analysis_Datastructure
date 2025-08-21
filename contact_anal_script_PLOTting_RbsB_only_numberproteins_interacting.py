import os
import sparse
import numpy as np
import matplotlib.pyplot as plt
import yaml

# --- Configuration ---

# List of folders to process
folder_paths = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/"
]

# Labels for the subplot titles
y_labels = ["AMBER", "CHARMM", "SIRAH hybrid"]

# The specific protein you want to plot
PROTEIN_TO_PLOT = "RbsB"

# Set the total simulation time for one replica in microseconds (µs).
# Adjust this value if your simulation time is different.
TOTAL_SIMULATION_TIME_US = 1.0

# --- Script ---

# Create a figure and a set of subplots in a 1x3 grid
# 1 row, 3 columns, independent y-axes, set DPI
fig, axes = plt.subplots(1, 3, figsize=(14, 4), sharey=False, dpi=600)

# Ensure 'axes' is always a list, even if there's only one subplot
if len(folder_paths) == 1:
    axes = [axes]

# Loop over each specified folder and its corresponding subplot axis
for i, (dir_path, ff_label) in enumerate(zip(folder_paths, y_labels)):
    ax = axes[i]
    print(f"Processing folder: {dir_path}")

    # Store data from all replicas to calculate mean and std dev
    all_replica_contacts = []
    time_axis = None

    try:
        # Read protein names from the YAML file in the current directory
        with open(os.path.join(dir_path, "protein_names.yaml"), "r") as f:
            protein_names = yaml.safe_load(f)["chain_labels"]

        # Find the chain label (e.g., 'A', 'B') for the protein we want to plot
        rbsb_label = None
        for label, name in protein_names.items():
            if name == PROTEIN_TO_PLOT:
                rbsb_label = label
                break

        if rbsb_label is None:
            print(
                f"Warning: '{PROTEIN_TO_PLOT}' not found in {os.path.join(dir_path, 'protein_names.yaml')}. Skipping folder.")
            continue

        # Convert the chain label character to a numerical index (A=0, B=1, etc.)
        rbsb_index = ord(rbsb_label) - 65

        # Get a sorted list of replica files to ensure consistent colors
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

            # Sum along the second dimension to get the number of contacts per protein per frame
            contacts_per_protein_per_frame = np.sum(binary_matrix, axis=1)

            # Extract the contact data for only the RbsB protein
            rbsb_contacts = contacts_per_protein_per_frame[rbsb_index]
            all_replica_contacts.append(rbsb_contacts)

            # Create the time axis in microseconds (only needs to be done once)
            if time_axis is None:
                num_frames = len(rbsb_contacts)
                time_axis = np.linspace(0, TOTAL_SIMULATION_TIME_US, num_frames)

            # Plot the number of contacts for this replica against time
            ax.plot(time_axis, rbsb_contacts)

        # --- Calculate and Plot Average Line ---
        if time_axis is not None and len(all_replica_contacts) > 1:
            mean_contacts = np.mean(all_replica_contacts, axis=0)
            # Plot the average line on top, make it stand out
            ax.plot(time_axis, mean_contacts, color='black', linewidth=0.5, zorder=5)

    except FileNotFoundError:
        print(f"Warning: Could not find 'protein_names.yaml' in {dir_path}. Skipping.")
        continue
    except Exception as e:
        print(f"An error occurred while processing {dir_path}: {e}")
        continue

    # --- Subplot Customization ---
    # Set the force field label as the title for each subplot
    # ax.set_title(ff_label, fontsize=18, fontweight='bold')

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

    # Set x-axis limits to give some padding ("zoom out")
    ax.set_xlim(-0.05, TOTAL_SIMULATION_TIME_US + 0.05)

    # Set specific ticks for x and y axes
    ax.set_xticks(np.arange(0, TOTAL_SIMULATION_TIME_US + 0.1, 0.2))
    ax.set_yticks(np.arange(0, 9, 1))

# --- Final Figure Customization ---
# Adjust layout to prevent labels from overlapping
plt.tight_layout()

# --- Save and Show Plot ---
# Save the plot as an SVG vector file before showing it
plt.savefig("RbsB_contacts_plot_horizontal.png", format="png", bbox_inches='tight')
print("Plot saved to RbsB_contacts_plot_horizontal.svg")

