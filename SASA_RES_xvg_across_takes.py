import os
import numpy as np
import matplotlib.pyplot as plt

# List of folders
folders = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/RbsB_across_takes/SASA_RES_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/RbsB_across_takes/SASA_RES_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/RbsB_across_takes/SASA_RES_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/RbsB_across_takes/SASA_RES_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/RbsB_across_takes/SASA_RES_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/RbsB_across_takes/SASA_RES_results/"
]

y_label = ["AMBER", "CHARMM\n", "SIRAH", "M3\n", "M2", "M2\n(PW)"]

# Function to load xvg files and calculate average and standard deviation
def load_xvg_files(directory):
    dataframes = []
    for i in range(1, 6):
        filename = f"RBSB_RES_SASA_{i}.xvg"
        filepath = os.path.join(directory, filename)
        if os.path.exists(filepath):
            data = np.loadtxt(filepath, comments=['@', '#'])
            residue_number = data[:, 0]
            average_area = data[:, 1]
            sd = data[:, 2]
            dataframes.append((residue_number, average_area, sd))
        else:
            print(f"File {filename} not found.")
    return dataframes

# Create subplots
fig, axs = plt.subplots(6, 1, figsize=(6, 5))

# Iterate over folders
for i, folder in enumerate(folders):
    # Load xvg files and calculate combined average and pooled standard deviation
    dataframes = load_xvg_files(folder)

    combined_residue_number = None
    combined_average_area = None
    combined_sd = None

    for residue_number, average_area, sd in dataframes:
        if combined_residue_number is None:
            combined_residue_number = residue_number
            combined_average_area = average_area
            combined_sd = sd
        else:
            combined_average_area += average_area
            combined_sd = np.sqrt(((combined_sd ** 2) + (sd ** 2)) / 2)

    combined_average_area /= len(dataframes)

    # Plot combined data
    axs[i].set_ylim(0, 2.6)  # Set y-axis limit
    axs[i].set_yticks([0, 1, 2])  # Set y-axis ticks
    # Move y-axis labels to the right side
    axs[i].tick_params(axis='y', labelright=True, labelleft=False, right=True)
    axs[i].set_ylabel(y_label[i])
    # Set y-axis tick labels with the Ångström squared symbol
    y_tick_labels = [f'{tick} $\mathrm{{\AA}}^2$' for tick in axs[i].get_yticks()]
    axs[i].set_yticklabels(y_tick_labels)
    # Use LaTeX for Å symbol in y-axis labels
    plt.rcParams["axes.formatter.use_mathtext"] = True
    axs[i].errorbar(combined_residue_number, combined_average_area, yerr=combined_sd, fmt='-', color='b', ecolor='r',capsize=2, markersize=2)
    axs[i].yaxis.grid(True, linestyle='-', alpha=0.3)
axs[-1].set_xlabel('Residue Number')
# Set y-axis tick labels with the Ångström symbol
y_tick_labels = [f'{tick} $\mathrm{{\AA}}$' for tick in axs[i].get_yticks()]

plt.subplots_adjust(hspace=1.11)  # Adjust vertical spacing between subplots

plt.tight_layout()
plt.show()