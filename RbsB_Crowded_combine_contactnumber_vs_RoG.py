import os
import sparse
import numpy as np
import matplotlib.pyplot as plt
import yaml

# --- Configuration ---

# Base directory for the SIRAH simulation data
BASE_DIR = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/"

# The specific protein to plot
PROTEIN_TO_PLOT = "RbsB"

# Number of replicas (or "Takes") to process
NUM_REPLICAS = 5

# Total simulation time for one replica in microseconds (µs)
TOTAL_SIMULATION_TIME_US = 1.0

# Colors for each replica, matching the matplotlib default color cycle
REPLICA_COLORS = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd']  # Blue, Orange, Green, Red, Purple

# --- Script ---

print("Starting analysis for SIRAH force field...")
print(f"Generating combined plot for {PROTEIN_TO_PLOT} across {NUM_REPLICAS} replicas.")

# --- Plotting Setup ---
# Create a figure with 5 rows and 1 column of subplots.
# sharex=True links the x-axes for easy comparison.
fig, axes = plt.subplots(
    NUM_REPLICAS, 1,
    figsize=(12, 15),
    dpi=300,
    sharex=True
)

# If there's only one replica, wrap `axes` in a list to avoid errors
if NUM_REPLICAS == 1:
    axes = [axes]

# Add a main title to the entire figure
fig.suptitle(f'RbsB: Contacts vs. RoG (SIRAH Force Field)', fontsize=20, fontweight='bold')

# --- Loop Through Replicas ---
for i in range(NUM_REPLICAS):
    replica_name = f"Take_{i + 1}"
    ax1 = axes[i]
    color = REPLICA_COLORS[i]  # Get the specific color for this replica
    print(f"\n--- Processing: {replica_name} ---")

    # Initialize variables for this replica
    time_axis_contacts = None
    rbsb_contacts = None
    time_axis_rog = None
    rog_values = None

    # 1. Process Number of Contacts Data
    try:
        protein_names_path = os.path.join(BASE_DIR, "protein_names.yaml")
        contacts_filename = f"contact_matrix_pep_skip_1_cutoff_5_{replica_name}.npz"
        contacts_npz_path = os.path.join(BASE_DIR, contacts_filename)

        if not os.path.exists(contacts_npz_path):
            raise FileNotFoundError(f"Contacts file not found: {contacts_npz_path}")

        with open(protein_names_path, "r") as f:
            protein_names = yaml.safe_load(f)["chain_labels"]

        rbsb_label = next((label for label, name in protein_names.items() if name == PROTEIN_TO_PLOT), None)
        if rbsb_label is None:
            raise ValueError(f"'{PROTEIN_TO_PLOT}' not found in {protein_names_path}.")

        rbsb_index = ord(rbsb_label) - 65

        sparse_arr = sparse.load_npz(contacts_npz_path)
        np_dense_arr = sparse_arr.todense()
        binary_matrix = np.sign(np_dense_arr)
        contacts_per_protein_per_frame = np.sum(binary_matrix, axis=1)
        rbsb_contacts = contacts_per_protein_per_frame[rbsb_index]

        num_frames = len(rbsb_contacts)
        time_axis_contacts = np.linspace(0, TOTAL_SIMULATION_TIME_US, num_frames)
        print(f"Successfully processed contacts data for {replica_name}.")

    except Exception as e:
        print(f"Warning: Could not process contacts data for {replica_name}. Reason: {e}")

    # 2. Process Radius of Gyration (RoG) Data with Running Average
    try:
        rog_xvg_path = os.path.join(BASE_DIR, replica_name, f"{PROTEIN_TO_PLOT}_gyrate.xvg")
        if not os.path.exists(rog_xvg_path):
            raise FileNotFoundError(f"RoG file not found: {rog_xvg_path}")

        rog_data = np.loadtxt(rog_xvg_path, comments=['@', '#'], usecols=(0, 1))

        time_ps = rog_data[:, 0]
        rog_values_raw = rog_data[:, 1]

        print(f"Successfully processed raw RoG data for {replica_name}.")

        # Calculate 50 ns running average
        if len(time_ps) > 1:
            time_step_ps = time_ps[1] - time_ps[0]
            # 50 ns = 50,000 ps
            window_size = int(50000 / time_step_ps)

            # Ensure window size is valid
            if window_size < 1: window_size = 1
            if window_size > len(rog_values_raw):
                print(
                    f"Warning: Window size ({window_size}) is larger than data length ({len(rog_values_raw)}). Skipping running average.")
                rog_values = rog_values_raw
                time_axis_rog = time_ps / 1_000_000
            else:
                print(
                    f"Applying {window_size * time_step_ps / 1000:.1f} ns running average (window of {window_size} frames)...")
                # Calculate the running average using convolution
                rog_values = np.convolve(rog_values_raw, np.ones(window_size) / window_size, mode='valid')
                # Adjust the time axis to match the averaged data length
                time_axis_rog = time_ps[window_size - 1:] / 1_000_000
        else:
            # If not enough data, use raw values
            rog_values = rog_values_raw
            time_axis_rog = time_ps / 1_000_000

    except Exception as e:
        print(f"Warning: Could not process RoG data for {replica_name}. Reason: {e}")

    # --- Plotting on the Subplot ---
    ax2 = ax1.twinx()  # Create the second y-axis for this subplot

    # Plot Contacts data (solid black line)
    if rbsb_contacts is not None:
        ax1.plot(time_axis_contacts, rbsb_contacts, color="black", label='Contacts', linestyle='-')

    # Plot RoG data (dashed colored line with running average)
    if rog_values is not None:
        ax2.plot(time_axis_rog, rog_values, color=color, label='RoG (50ns avg)', linestyle='--', linewidth=2)

    # --- Subplot Customization ---
    ax1.set_ylabel('Num. Contacts', fontsize=12, color="black")
    ax1.tick_params(axis='y', labelcolor="black", labelsize=10)
    ax1.set_ylim(0, 8)
    ax1.set_yticks(np.arange(0, 9, 1))

    ax2.set_ylabel('RoG (nm)', fontsize=12, color=color)
    ax2.tick_params(axis='y', labelcolor=color, labelsize=10)
    ax2.set_ylim(1.9, 2.2)
    ax2.set_yticks(np.arange(1.9, 2.21, 0.1))

    ax1.grid(axis='y', linestyle=':', alpha=0.7)
    ax1.set_title(replica_name, fontsize=14, loc='left')

    # Add a single legend to the first subplot for clarity.
    if i == 0:
        lines1, labels1 = ax1.get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        ax2.legend(lines1 + lines2, labels1 + labels2, loc='upper right', fontsize=10)

# --- Final Figure Customization ---

# Add the x-axis label only to the last (bottom) subplot
axes[-1].set_xlabel('Time (µs)', fontsize=14)
plt.xlim(-0.05, TOTAL_SIMULATION_TIME_US + 0.05)

# Adjust layout to prevent titles and labels from overlapping
fig.tight_layout(rect=[0, 0, 1, 0.96])  # Adjust rect to make space for suptitle

# --- Save and Show Plot ---
output_filename = "RbsB_Contacts_vs_RoG_SIRAH_AllTakes_RoG_Avg.svg"
plt.savefig(output_filename, format="svg", bbox_inches='tight')
print(f"\nCollage plot saved to {output_filename}")

