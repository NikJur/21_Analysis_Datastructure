import os
import sparse
import numpy as np
import yaml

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
PROTEIN_OF_INTEREST = "RbsB"

# The total simulation time for a single replica in microseconds (µs).
# This is used to convert frame counts into a meaningful time unit.
TOTAL_SIMULATION_TIME_US = 1.0


# --- Script ---

def calculate_total_average_interaction_lengths():
    """
    Calculates and prints the total average interaction length and standard
    deviation for a protein of interest (RbsB) within each force field.

    This function processes data from multiple simulation directories. For each
    force field, it identifies all interaction events involving RbsB, regardless
    of the partner protein. It calculates the duration of every continuous
    contact event and aggregates these durations across all partners and all
    replicas. Finally, it computes and prints a single mean interaction
    duration and its standard deviation for the force field.
    """
    # Loop over each specified folder and its corresponding force field label.
    for dir_path, ff_label in zip(folder_paths, ff_labels):
        print(f"\n--- Processing Force Field: {ff_label} ---")

        # This list will store every interaction duration from all partners and replicas.
        all_ff_interaction_lengths_us = []

        try:
            # --- Load metadata and identify protein indices ---
            yaml_path = os.path.join(dir_path, "protein_names.yaml")
            with open(yaml_path, "r") as f:
                protein_names = yaml.safe_load(f)["chain_labels"]

            # Find the chain label and numerical index for the protein of interest.
            poi_label, poi_index, poi_found = None, None, False
            for label, name in protein_names.items():
                if name == PROTEIN_OF_INTEREST:
                    poi_label = label
                    poi_index = ord(label) - 65  # Convert 'A'->0, 'B'->1, etc.
                    poi_found = True
                    break

            if not poi_found:
                print(f"Warning: '{PROTEIN_OF_INTEREST}' not found in {yaml_path}. Skipping.")
                continue

            # Get a sorted list of replica files to ensure consistent processing.
            npz_files = sorted([f for f in os.listdir(dir_path) if f.endswith(".npz")])
            if not npz_files:
                print(f"Warning: No .npz files found in {dir_path}.")
                continue

            # --- Iterate through all potential interaction partners ---
            for partner_label, partner_name in protein_names.items():
                if partner_name == PROTEIN_OF_INTEREST:
                    continue

                partner_index = ord(partner_label) - 65
                num_frames = 0

                # --- Process all replicas for this specific protein pair ---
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
                        interaction_lengths_us = interaction_lengths_frames * time_step_us

                        # Add the durations to the master list for the entire force field.
                        all_ff_interaction_lengths_us.extend(interaction_lengths_us)

            # --- Calculate and print the final average and SD for the entire force field ---
            if all_ff_interaction_lengths_us:
                total_average_length = np.mean(all_ff_interaction_lengths_us)
                total_std_dev = np.std(all_ff_interaction_lengths_us)
                print(
                    f"> Total average interaction length for {PROTEIN_OF_INTEREST}: {total_average_length:.4f} ± {total_std_dev:.4f} µs")
            else:
                print(f"> No interactions found for {PROTEIN_OF_INTEREST} in this force field.")

        except FileNotFoundError:
            print(f"Warning: Could not find 'protein_names.yaml' in {dir_path}. Skipping.")
            continue
        except Exception as e:
            print(f"An error occurred while processing {dir_path}: {e}")
            continue


if __name__ == '__main__':
    calculate_total_average_interaction_lengths()
