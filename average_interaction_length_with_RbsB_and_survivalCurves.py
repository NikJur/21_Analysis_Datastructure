import os
import sparse
import numpy as np
import yaml
import matplotlib.pyplot as plt

# --- Configuration ---

# A list of all 6 folders to process (3 atomistic + 3 coarse-grained).
# Ensure these paths are correct for your system.
folder_paths = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/"
]

# Labels for the force fields corresponding to the folder paths.
ff_labels = ["AMBER", "CHARMM", "SIRAH hybrid", "Martini 3", "Martini 2", "Martini 2 PW"]

# The specific protein whose interactions you want to analyze.
# You can change "RbsB" to "SpeA" or any other protein name present in the YAML files.
PROTEIN_OF_INTEREST = "RbsB"

# The total simulation time for a single replica in microseconds (µs).
TOTAL_SIMULATION_TIME_US = 1.0


# --- Script ---

def analyze_and_plot_survival_curves():
    """
    Calculates interaction statistics and plots survival curves for multiple force fields.

    This function iterates through specified simulation directories. For each
    force field, it computes the mean and standard deviation of all interaction
    durations involving a protein of interest. It stores the duration data for
    each force field. After processing all directories, it generates and saves a
    single log-log plot showing the interaction survival curve for each force
    field, allowing for direct comparison of interaction lifetimes.
    """
    # Dictionary to store the list of interaction durations for each force field.
    all_ff_data = {}

    # Loop over each specified folder and its corresponding force field label.
    for dir_path, ff_label in zip(folder_paths, ff_labels):
        print(f"\n--- Processing Force Field: {ff_label} ---")

        all_interaction_lengths_us = []

        try:
            # --- Load metadata and identify protein indices ---
            yaml_path = os.path.join(dir_path, "protein_names.yaml")
            with open(yaml_path, "r") as f:
                protein_names = yaml.safe_load(f)["chain_labels"]

            poi_index, poi_found = None, False
            for label, name in protein_names.items():
                if name == PROTEIN_OF_INTEREST:
                    poi_index = ord(label) - 65  # 'A'->0, 'B'->1, etc.
                    poi_found = True
                    break

            if not poi_found:
                print(f"Warning: '{PROTEIN_OF_INTEREST}' not found. Skipping.")
                continue

            npz_files = sorted([f for f in os.listdir(dir_path) if f.endswith(".npz")])
            if not npz_files:
                print(f"Warning: No .npz files found in {dir_path}.")
                continue

            # --- Aggregate interaction data ---
            num_frames = 0
            for partner_label, partner_name in protein_names.items():
                if partner_name == PROTEIN_OF_INTEREST:
                    continue
                partner_index = ord(partner_label) - 65

                for file in npz_files:
                    sparse_arr = sparse.load_npz(os.path.join(dir_path, file))
                    np_dense_arr = sparse_arr.todense()

                    if num_frames == 0:
                        num_frames = np_dense_arr.shape[2]

                    is_in_contact = np.sign(np_dense_arr[poi_index, partner_index, :])
                    if np.any(is_in_contact):
                        diff = np.diff(np.concatenate(([False], is_in_contact, [False])).astype(int))
                        start_indices = np.where(diff == 1)[0]
                        end_indices = np.where(diff == -1)[0]
                        interaction_lengths_frames = end_indices - start_indices

                        time_step_us = TOTAL_SIMULATION_TIME_US / num_frames
                        all_interaction_lengths_us.extend(interaction_lengths_frames * time_step_us)

            # --- Calculate and print stats for the current force field ---
            if all_interaction_lengths_us:
                mean_duration = np.mean(all_interaction_lengths_us)
                std_duration = np.std(all_interaction_lengths_us)
                print(f"> Mean Interaction: {mean_duration:.4f} ± {std_duration:.4f} µs")
                # Store the collected data for final plotting
                all_ff_data[ff_label] = all_interaction_lengths_us
            else:
                print(f"> No interactions found for {PROTEIN_OF_INTEREST}.")

        except FileNotFoundError:
            print(f"Warning: Could not find 'protein_names.yaml' in {dir_path}. Skipping.")
            continue
        except Exception as e:
            print(f"An error occurred while processing {dir_path}: {e}")
            continue

    # --- Generate Survival Plot After All Data is Collected ---
    print("\n--- Generating Survival Curve Plot ---")

    # Custom color palette mapping full force field names to specified colors.
    color_map = {
        'AMBER': 'olive',
        'CHARMM': 'cyan',
        'SIRAH hybrid': 'brown',
        'Martini 3': 'magenta',
        'Martini 2': 'orange',
        'Martini 2 PW': 'blue'
    }

    plt.figure(figsize=(12, 8))

    for ff_label, durations in all_ff_data.items():
        if not durations:
            continue

        # Sort durations to calculate the empirical cumulative distribution.
        sorted_durations = np.sort(durations)
        # The y-axis (survival probability) is 1 - CDF.
        survival_prob = 1. - np.arange(len(sorted_durations)) / len(sorted_durations)

        plt.plot(
            sorted_durations,
            survival_prob,
            label=ff_label,
            color=color_map.get(ff_label, 'black'),  # Default to black if label not in map
            linewidth=2
        )

    # Use log scales to visualize the wide range of durations and probabilities
    plt.xscale('log')
    plt.yscale('log')
    # Set tick label sizes
    plt.tick_params(axis='y', labelsize=16)
    plt.tick_params(axis='x', labelsize=16)

    # plt.title('Protein Interaction Survival Curves', fontsize=18)
    plt.xlabel('Interaction Duration, t (µs) [Log Scale]', fontsize=18)
    plt.ylabel('Survival Probability, P(duration > t) [Log Scale]', fontsize=18)
    # plt.legend(title='Force Field', fontsize=12)
    plt.grid(True, which="both", ls="--", linewidth=0.5)
    plt.tight_layout()

    # --- MODIFIED LINE ---
    # Save the final plot with the protein of interest in the filename.
    filename = f"interaction_survival_curves_{PROTEIN_OF_INTEREST}.png"
    plt.savefig(filename, dpi=600)
    plt.close()
    print(f"Plot saved successfully to {filename}")


if __name__ == '__main__':
    analyze_and_plot_survival_curves()