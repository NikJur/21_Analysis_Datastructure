import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import linregress

# List of folders
folder_paths = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/"
]

Y_LABEL = ["AMBER", "CHARMM", "SIRAH", "M3", "M2", "M2 (PW)"]
COLOURS = ['blue','orange','green','red','purple','brown']


all_across_FFs = []
averages_across_FFs = []
std_devs_across_FFs = []

for main_folder_path in folder_paths:

    # Initialize lists to store results for plotting
    replica_names = []
    all_diffusion_coefficients = []
    averages = []

    # Loop over folders that match the pattern 'Take_*'
    for folder_name in os.listdir(main_folder_path):
        if folder_name.startswith("Take_"):
            folder_path = os.path.join(main_folder_path, folder_name)

            # List of filenames to be read
            filenames = [os.path.join(folder_path, f'diff_RbsB_SpeA_FkpA_{i * 100000}_{(i + 1) * 100000}.xvg') for i in
                         range(10)]

            # Initialize lists to hold time and MSD data
            time = None
            msd_data = []


            # Function to parse the data from the file
            def parse_file(filename):
                tau = []
                msd = []
                with open(filename, 'r') as file:
                    lines = file.readlines()
                    for line in lines:
                        if line.startswith("#") or line.startswith("@"):
                            continue
                        data = line.split()
                        tau.append(float(data[0]))
                        msd.append(float(data[2]))  # 1 = RbsB, 2 = SpeA, 3 = FkpA             #######################################################
                return tau, msd


            # Read data from each file
            for filename in filenames:
                if os.path.isfile(filename):
                    tau, msd = parse_file(filename)
                    if time is None:
                        time = tau  # Set the time array from the first file
                    if len(time) == len(msd):
                        msd_data.append(msd)  # Append only if lengths match
                    else:
                        print(f"Warning: Length mismatch in file {filename} (time: {len(time)}, msd: {len(msd)})")

            # Convert lists to numpy arrays for easier manipulation
            time = np.array(time)
            msd_data = np.array(msd_data)

            # Select the data points between 200000 and 400000 picoseconds
            start_time = 2000
            end_time = 4000
            time_mask = (time >= start_time) & (time <= end_time)

            # Initialize list to hold the slopes from the linear fits
            slopes = []

            # Perform linear fit for each dataset
            for msd in msd_data:
                slope, intercept, r_value, p_value, std_err = linregress(time[time_mask], msd[time_mask])
                slopes.append(slope)

            # Convert slopes to diffusion coefficients in 1e-5 cm^2/s
            diffusion_coefficients = [slope * 1e2 for slope in slopes]

            # Store results for plotting
            replica_names.append(folder_name)
            all_diffusion_coefficients.extend(diffusion_coefficients)

    average_coeffs = np.mean(all_diffusion_coefficients)
    std_dev_coeffs = np.std(all_diffusion_coefficients)

    all_across_FFs.append(all_diffusion_coefficients)
    averages_across_FFs.append(average_coeffs)
    std_devs_across_FFs.append(std_dev_coeffs)

# Calculate overall range of all diffusion coefficients
all_diffusion_coefficients_combined = np.concatenate(all_across_FFs)
overall_range = (np.min(all_diffusion_coefficients_combined), np.max(all_diffusion_coefficients_combined))

# Create the plot
fig, ax = plt.subplots(figsize = (6,4))

for i, folder in enumerate(all_across_FFs):
    # Plot all diffusion coefficients at the same x-tick
    ax.scatter([Y_LABEL[i]] * len(folder), folder, color=COLOURS[i], alpha=0.3, label=Y_LABEL[i])
    # Plot black scatter dot for each folder's mean diffusion coefficient
    ax.scatter(Y_LABEL[i], averages_across_FFs[i], color='black', marker='^')

    print(Y_LABEL[i] + " Mean D_coeff:", averages_across_FFs[i])
    print(f"{Y_LABEL[i]} Std Dev D_coeff: {std_devs_across_FFs[i]:.5f}")

print(f"Overall Range of D_coeff: {overall_range[0]:.5f} to {overall_range[1]:.5f}")


## Add Mean to Legend
# access legend objects automatically created from data
handles, labels = plt.gca().get_legend_handles_labels()
# create manual symbols for legend
line = plt.Line2D([0], [0], label='Mean', color='black', linestyle='',marker='^')

# add manual symbols to auto legend
handles.extend([line])
plt.legend(handles=handles, loc='center left', bbox_to_anchor=(1, 0.5))


plt.ylabel('D_RbsB (1e-5 cm^2/s)')                                      ##############################################
plt.title('Diffusion coefficients (SpeA)')                              ##############################################
plt.xticks(rotation=45)
plt.ylim(0,0.10)
plt.tight_layout()
plt.show()