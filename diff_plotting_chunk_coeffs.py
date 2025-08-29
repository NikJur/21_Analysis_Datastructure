import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import linregress

# --- CONFIGURATION ---

# List of proteins to analyze and their corresponding column index in the .xvg file.
PROTEINS_TO_ANALYZE = {
    "RbsB": 1,
    "SpeA": 2,
    "FkpA": 3
}

# List of folders containing the simulation data for different force fields.
folder_paths = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/"
]

# Labels and colors for the plot, corresponding to the folder_paths list.
Y_LABEL = ["AMBER", "CHARMM", "SIRAH hybrid", "M3", "M2", "M2PW"]
COLOURS = ['olive', 'cyan', 'brown', 'magenta', 'orange', 'blue']


# --- [EDIT] FONT AND LABEL SIZE CONFIGURATION ---
# This section updates the default plotting parameters for font sizes.
plt.rcParams.update({
    'font.size': 18,                # Default font size for text
    'axes.labelsize': 18,           # Fontsize of the x and y labels
    'axes.titlesize': 18,           # Fontsize of the subplot titles
    'xtick.labelsize': 16,          # Fontsize of the x-axis tick labels
    'ytick.labelsize': 16,          # Fontsize of the y-axis tick labels
    'legend.fontsize': 18,          # Fontsize of the legend
})
# --- END OF EDIT ---


def parse_file(filename, column_index):
    """
    Parses a GROMACS .xvg file to extract time and MSD values for a specific column.
    Skips lines starting with '#' or '@'.
    Args:
        filename (str): The path to the .xvg file.
        column_index (int): The data column to read for MSD.
    Returns:
        tuple: A tuple containing two lists, (time, msd).
    """
    tau, msd = [], []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith("#") or line.startswith("@"):
                continue
            data = line.split()
            try:
                tau.append(float(data[0]))
                msd.append(float(data[column_index]))
            except (ValueError, IndexError):
                print(f"Warning: Could not parse line in {filename}: {line.strip()}")
                continue
    return tau, msd


# --- PLOTTING SETUP ---
# Create a figure with 1 row and 3 columns of subplots.
fig, axes = plt.subplots(1, 3, figsize=(18, 6))

# Loop through each protein to create its corresponding subplot.
for ax, (protein_name, column_idx) in zip(axes, PROTEINS_TO_ANALYZE.items()):

    all_across_FFs = []
    averages_across_FFs = []
    stdevs_across_FFs = []

    # Loop through each force field to calculate data for the current protein.
    for main_folder_path in folder_paths:
        all_diffusion_coefficients = []

        # Loop over replica folders ('Take_*').
        for folder_name in os.listdir(main_folder_path):
            if folder_name.startswith("Take_"):
                folder_path = os.path.join(main_folder_path, folder_name)

                filenames = [os.path.join(folder_path, f'diff_RbsB_SpeA_FkpA_{i * 100000}_{(i + 1) * 100000}.xvg') for i in
                             range(10)]

                for filename in filenames:
                    if os.path.isfile(filename):
                        tau, msd = parse_file(filename, column_idx)

                        if len(tau) != len(msd) or not tau:
                            continue

                        time = np.array(tau)
                        msd_array = np.array(msd)

                        start_time, end_time = 2000, 4000
                        time_mask = (time >= start_time) & (time <= end_time)

                        if not np.any(time_mask):
                            continue

                        slope, _, _, _, _ = linregress(time[time_mask], msd_array[time_mask])

                        diffusion_coefficient = (slope / 6) * 1e5
                        all_diffusion_coefficients.append(diffusion_coefficient)

        # Store the results for the current force field.
        if all_diffusion_coefficients:
            averages_across_FFs.append(np.mean(all_diffusion_coefficients))
            stdevs_across_FFs.append(np.std(all_diffusion_coefficients))
            all_across_FFs.append(all_diffusion_coefficients)
        else:
            averages_across_FFs.append(np.nan)
            stdevs_across_FFs.append(np.nan)
            all_across_FFs.append([])

    # --- PRINTING THE MEANS AND STANDARD DEVIATIONS ---
    print(f"--- Mean ± StDev Diffusion Coefficients for {protein_name} (D in 10^7 nm^2/s) ---")
    for i, label in enumerate(Y_LABEL):
        if not np.isnan(averages_across_FFs[i]):
            print(f"{label:>8}: {averages_across_FFs[i]:.4f} ± {stdevs_across_FFs[i]:.4f}")
        else:
            print(f"{label:>8}: Not Available")
    print("-" * 70)

    # --- Plotting on the current subplot (ax) ---
    for i, folder_data in enumerate(all_across_FFs):
        if not folder_data:
            continue
        ax.scatter([Y_LABEL[i]] * len(folder_data), folder_data, color=COLOURS[i], alpha=0.3, label=Y_LABEL[i],
                   zorder=2)
        ax.scatter(Y_LABEL[i], averages_across_FFs[i], color='black', marker='^', zorder=3)

    # --- SUBPLOT-SPECIFIC ADJUSTMENTS ---
    ax.set_title(protein_name)
    ax.set_xticklabels(Y_LABEL, rotation=45, ha="right")
    ax.set_xticks(range(len(Y_LABEL)))
    ax.set_ylim(0, 20)
    ax.set_ylabel('D (10$^7$ nm$^2$/s)')

    # Create a unique legend for each subplot.
    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    mean_marker = plt.Line2D([], [], color='black', marker='^', linestyle='None', label='Mean (in silico)')
    by_label['Mean (in silico)'] = mean_marker
    # ax.legend(by_label.values(), by_label.keys())


# Adjust layout to prevent labels from overlapping.
plt.tight_layout()
output_filename = "RbsB_SpeA_FkpA_diff_coeff.png"
plt.savefig(output_filename, dpi=600, bbox_inches='tight')

plt.show()
