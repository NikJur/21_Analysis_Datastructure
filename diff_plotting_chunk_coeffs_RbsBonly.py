import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import linregress

# List of folders in the original order
folder_paths = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_CHARMM/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/AF_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/AF_CHARMM/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/AF_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_CHARMM/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/2DRI_withRibose_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1ba2_A_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1ba2_A_CHARMM/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1ba2_A_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1ba2_B_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1ba2_B_CHARMM/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1ba2_B_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1urp_actual_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1urp_actual_CHARMM/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1urp_actual_SIRAH/"
]

# Labels for Y-axis
Y_LABEL = [
    "2DRI_AMBER", "2DRI_CHARMM", "2DRI_SIRAH",
    "AF_AMBER", "AF_CHARMM", "AF_SIRAH",
    "2DRI_withRibose_AMBER", "2DRI_withRibose_CHARMM", "2DRI_withRibose_SIRAH",
    "1ba2_A_AMBER", "1ba2_A_CHARMM", "1ba2_A_SIRAH",
    "1ba2_B_AMBER", "1ba2_B_CHARMM", "1ba2_B_SIRAH",
    "1urp_actual_AMBER", "1urp_actual_CHARMM", "1urp_actual_SIRAH"
]

# Assign colors based on force fields
COLOURS = ["red", "yellow", "blue",  # 1ba2_A
           "red", "yellow", "blue",  # AF
           "red", "yellow", "blue",  # AF
           "red", "yellow", "blue",  # AF
           "red", "yellow", "blue",  # AF
           "red", "yellow", "blue"]  # 2DRI

all_across_FFs = []
averages_across_FFs = []
std_devs_across_FFs = []

for main_folder_path in folder_paths:
    all_diffusion_coefficients = []

    for folder_name in os.listdir(main_folder_path):
        if folder_name.startswith("Take_"):
            folder_path = os.path.join(main_folder_path, folder_name)

            filenames = [os.path.join(folder_path, f'diff_RbsB_{i * 100000}_{(i + 1) * 100000}.xvg') for i in range(10)]

            time = None
            msd_data = []

            def parse_file(filename):
                tau, msd = [], []
                with open(filename, 'r') as file:
                    for line in file:
                        if line.startswith("#") or line.startswith("@"):
                            continue
                        data = line.split()
                        if len(data) < 2:
                            continue
                        try:
                            tau.append(float(data[0]))
                            msd.append(float(data[1]))
                        except ValueError:
                            continue
                return tau, msd

            for filename in filenames:
                if os.path.isfile(filename):
                    tau, msd = parse_file(filename)
                    if time is None:
                        time = tau
                    if len(time) == len(msd):
                        msd_data.append(msd)
                    else:
                        tau, msd = tau[:-2], msd[:-2]
                        if len(time) == len(msd):
                            msd_data.append(msd)

            if not msd_data:
                continue

            time = np.array(time)
            msd_data = np.array(msd_data)

            start_time, end_time = 2000, 4000
            time_mask = (time >= start_time) & (time <= end_time)

            slopes = []
            for msd in msd_data:
                slope, _, _, _, _ = linregress(time[time_mask], msd[time_mask])
                slopes.append(slope)

            diffusion_coefficients = [slope * 1e2 for slope in slopes]
            all_diffusion_coefficients.extend(diffusion_coefficients)

    if all_diffusion_coefficients:
        averages_across_FFs.append(np.mean(all_diffusion_coefficients))
        std_devs_across_FFs.append(np.std(all_diffusion_coefficients))
    else:
        averages_across_FFs.append(None)
        std_devs_across_FFs.append(None)

    all_across_FFs.append(all_diffusion_coefficients)

# Overall range of diffusion coefficients
all_diffusion_coefficients_combined = np.concatenate([x for x in all_across_FFs if x])
overall_range = (np.min(all_diffusion_coefficients_combined), np.max(all_diffusion_coefficients_combined))

# Plot
fig, ax = plt.subplots(figsize=(6, 4))

for i, folder in enumerate(all_across_FFs):
    if folder:
        ax.scatter([Y_LABEL[i]] * len(folder), folder, color=COLOURS[i], alpha=0.3, label=Y_LABEL[i])
        ax.scatter(Y_LABEL[i], averages_across_FFs[i], color='black', marker='^')

        print(f"{Y_LABEL[i]} Mean D_coeff: {averages_across_FFs[i]:.5f}")
        print(f"{Y_LABEL[i]} Std Dev D_coeff: {std_devs_across_FFs[i]:.5f}")

print(f"Overall Range of D_coeff: {overall_range[0]:.5f} to {overall_range[1]:.5f}")

handles, _ = plt.gca().get_legend_handles_labels()
line = plt.Line2D([0], [0], label='Mean', color='black', linestyle='', marker='^')
handles.append(line)
import matplotlib.lines as mlines

# Define legend entries
amber_legend = mlines.Line2D([], [], color='red', marker='o', linestyle='None', label='AMBER')
charmm_legend = mlines.Line2D([], [], color='yellow', marker='o', linestyle='None', label='CHARMM')
sirah_legend = mlines.Line2D([], [], color='blue', marker='o', linestyle='None', label='SIRAH')
mean_legend = mlines.Line2D([], [], color='black', marker='^', linestyle='None', label='Mean')

# Create the legend
plt.legend(handles=[amber_legend, charmm_legend, sirah_legend, mean_legend],
           loc='center left', bbox_to_anchor=(1, 0.5))

plt.ylabel('D_RbsB (1e-5 cm²/s)')
plt.title('Diffusion Coefficients (RbsB)')
plt.xticks(rotation=55)
plt.ylim(0, 0.10)
plt.tight_layout()
plt.show()
