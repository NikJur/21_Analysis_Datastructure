import os
import sparse
import numpy as np
import yaml
import matplotlib.pyplot as plt

# --- Configuration ---

# A list of all 6 folders to process (3 atomistic + 3 coarse-grained).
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
PROTEIN_OF_INTEREST = "SpeA"

# The total simulation time for a single replica in microseconds (µs).
TOTAL_SIMULATION_TIME_US = 1.0

# Number of bootstrap iterations for CI calculation. 500 is a good balance.
N_BOOTSTRAPS = 500


# --- Helper Function for Bootstrapping ---

def bootstrap_survival_ci(replica_data, n_bootstraps=500, ci=95):
    """
    Calculates the confidence interval for a survival curve via bootstrapping.

    Args:
        replica_data (list of lists): A list where each inner list contains the
            interaction durations from a single replica.
        n_bootstraps (int): The number of bootstrap samples to generate.
        ci (int): The desired confidence interval (e.g., 95 for 95%).

    Returns:
        tuple: A tuple containing (x_coords, ci_lower, ci_upper) for plotting.
    """
    n_replicas = len(replica_data)
    if n_replicas < 2:
        return None, None, None  # Cannot bootstrap with fewer than 2 replicas

    # Create a common set of time points to evaluate all curves on
    pooled_data = np.concatenate(replica_data)
    x_coords = np.logspace(np.log10(max(np.min(pooled_data), 1e-5)), np.log10(np.max(pooled_data)), 200)

    bootstrap_curves = []
    for _ in range(n_bootstraps):
        # Create a bootstrap sample by resampling replicas with replacement
        bootstrap_indices = np.random.choice(n_replicas, size=n_replicas, replace=True)
        bootstrap_sample_data = np.concatenate([replica_data[i] for i in bootstrap_indices])

        # Calculate the survival curve for this bootstrap sample
        sorted_durations = np.sort(bootstrap_sample_data)
        survival_prob = 1. - np.arange(len(sorted_durations)) / len(sorted_durations)

        # Interpolate the curve onto the common x-coordinates
        # We add a 0 at the end of x_coords to handle the end of the curve
        interp_curve = np.interp(x_coords, sorted_durations, survival_prob, right=0)
        bootstrap_curves.append(interp_curve)

    # Calculate the lower and upper bounds of the confidence interval
    lower_bound = (100 - ci) / 2
    upper_bound = 100 - lower_bound
    ci_lower = np.percentile(bootstrap_curves, lower_bound, axis=0)
    ci_upper = np.percentile(bootstrap_curves, upper_bound, axis=0)

    return x_coords, ci_lower, ci_upper


# --- Main Analysis Script ---

def analyze_and_plot_survival_curves():
    """
    Calculates interaction statistics and plots survival curves with CIs.
    """
    # This dictionary will store data grouped by replica for each force field.
    # Format: { 'AMBER': [[rep1_data], [rep2_data], ...], ... }
    all_ff_data = {}

    for dir_path, ff_label in zip(folder_paths, ff_labels):
        print(f"\n--- Processing Force Field: {ff_label} ---")

        try:
            yaml_path = os.path.join(dir_path, "protein_names.yaml")
            with open(yaml_path, "r") as f:
                protein_names = yaml.safe_load(f)["chain_labels"]

            poi_index = next((ord(lbl) - 65 for lbl, name in protein_names.items() if name == PROTEIN_OF_INTEREST),
                             None)
            if poi_index is None:
                print(f"Warning: '{PROTEIN_OF_INTEREST}' not found. Skipping.")
                continue

            npz_files = sorted([f for f in os.listdir(dir_path) if f.endswith(".npz")])
            if not npz_files:
                print(f"Warning: No .npz files found in {dir_path}.")
                continue

            # --- Aggregate data per replica ---
            ff_replica_data = []
            num_frames = 0
            for file_path in [os.path.join(dir_path, f) for f in npz_files]:
                replica_durations = []
                sparse_arr = sparse.load_npz(file_path)
                np_dense_arr = sparse_arr.todense()
                if num_frames == 0: num_frames = np_dense_arr.shape[2]

                for partner_label, partner_name in protein_names.items():
                    if partner_name == PROTEIN_OF_INTEREST: continue
                    partner_index = ord(partner_label) - 65
                    is_in_contact = np.sign(np_dense_arr[poi_index, partner_index, :])
                    if np.any(is_in_contact):
                        diff = np.diff(np.concatenate(([False], is_in_contact, [False])).astype(int))
                        interaction_lengths_frames = np.where(diff == -1)[0] - np.where(diff == 1)[0]
                        time_step_us = TOTAL_SIMULATION_TIME_US / num_frames
                        replica_durations.extend(interaction_lengths_frames * time_step_us)

                if replica_durations:
                    ff_replica_data.append(replica_durations)

            if ff_replica_data:
                all_ff_data[ff_label] = ff_replica_data
                pooled_data = np.concatenate(ff_replica_data)
                print(f"> Mean Interaction: {np.mean(pooled_data):.4f} ± {np.std(pooled_data):.4f} µs")
                print(f"  (Data collected from {len(ff_replica_data)} replicas)")
            else:
                print(f"> No interactions found for {PROTEIN_OF_INTEREST}.")

        except Exception as e:
            print(f"An error occurred while processing {dir_path}: {e}")
            continue

    # --- Generate Survival Plot ---
    print("\n--- Generating Survival Curve Plot with 95% CI ---")

    color_map = {
        'AMBER': 'olive', 'CHARMM': 'cyan', 'SIRAH hybrid': 'brown',
        'Martini 3': 'magenta', 'Martini 2': 'orange', 'Martini 2 PW': 'blue'
    }
    plt.figure(figsize=(12, 8))

    for ff_label, replica_data in all_ff_data.items():
        color = color_map.get(ff_label, 'black')

        # 1. Calculate and plot the mean survival curve from all pooled data
        pooled_durations = np.sort(np.concatenate(replica_data))
        mean_survival_prob = 1. - np.arange(len(pooled_durations)) / len(pooled_durations)
        plt.plot(pooled_durations, mean_survival_prob, label=ff_label, color=color, linewidth=2)

        # 2. Calculate and plot the bootstrapped 95% Confidence Interval
        x_coords, ci_lower, ci_upper = bootstrap_survival_ci(replica_data, n_bootstraps=N_BOOTSTRAPS)
        if x_coords is not None:
            plt.fill_between(x_coords, ci_lower, ci_upper, color=color, alpha=0.1, linewidth=0)

    plt.xscale('log')
    plt.yscale('log')
    plt.tick_params(axis='both', which='major', labelsize=16)
    plt.xlabel('Interaction Duration, t (µs) [Log Scale]', fontsize=18)
    plt.ylabel('Survival Probability, P(duration > t) [Log Scale]', fontsize=18)
    # plt.legend(title='Force Field', fontsize=12)
    plt.grid(True, which="both", ls="--", linewidth=0.5)
    plt.tight_layout()

    filename = f"interaction_survival_curves_{PROTEIN_OF_INTEREST}_with_CI.png"
    plt.savefig(filename, dpi=600)
    plt.close()
    print(f"Plot saved successfully to {filename}")


if __name__ == '__main__':
    analyze_and_plot_survival_curves()