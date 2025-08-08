import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import linregress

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
Y_LABEL = ["AMBER", "CHARMM", "SIRAH hybrid", "M3", "M2", "M2 (PW)"]
COLOURS = ['blue', 'orange', 'green', 'red', 'purple', 'brown']

# Initialize lists to store aggregated results from all force fields.
all_across_FFs = []
averages_across_FFs = []
std_devs_across_FFs = []

# Main loop to iterate over each force field's main directory.
for i, main_folder_path in enumerate(folder_paths):

    # Initialize lists to store results for the current force field.
    all_diffusion_coefficients = []

    # Loop over subdirectories that match the pattern 'Take_*', representing replicas.
    for folder_name in os.listdir(main_folder_path):
        if folder_name.startswith("Take_"):
            folder_path = os.path.join(main_folder_path, folder_name)

            # The filenames seem to use nanoseconds (e.g., 100) instead of picoseconds (e.g., 100000).
            filenames = [os.path.join(folder_path, f'diff_Ecotin_{j * 100}_{(j + 1) * 100}.xvg') for j in range(10)]


            def parse_file(filename):
                """
                Parses a GROMACS .xvg file to extract time and MSD values.
                Skips lines starting with '#' or '@'.
                Args:
                    filename (str): The path to the .xvg file.
                Returns:
                    tuple: A tuple containing two lists, (time, msd).
                """
                tau = []
                msd = []
                with open(filename, 'r') as file:
                    for line in file:
                        if line.startswith("#") or line.startswith("@"):
                            continue
                        data = line.split()
                        tau.append(float(data[0]))
                        # Column 1 corresponds to Ecotin's MSD.
                        msd.append(float(data[1]))
                return tau, msd


            # --- FIX: Process each file independently ---
            # Read and parse data from each chunk file.
            for filename in filenames:
                if os.path.isfile(filename):
                    tau, msd = parse_file(filename)

                    # Check for internal consistency in the file
                    if len(tau) != len(msd):
                        print(f"Warning: Internal length mismatch in file {filename}. Skipping this file.")
                        continue

                    # Convert lists to numpy arrays for this specific file.
                    time = np.array(tau)
                    msd_array = np.array(msd)

                    # Define the time range (in picoseconds) for the linear fit.
                    start_time = 2000
                    end_time = 4000
                    time_mask = (time >= start_time) & (time <= end_time)

                    # Ensure there are points to fit
                    if not np.any(time_mask):
                        continue

                    # Perform linear regression
                    slope, intercept, r_value, p_value, std_err = linregress(time[time_mask], msd_array[time_mask])

                    # Convert slope to diffusion coefficient and store it
                    # The factor of 1e2 is a unit conversion to 1e-5 cm^2/s.
                    diffusion_coefficient = slope * 1e2
                    all_diffusion_coefficients.append(diffusion_coefficient)

    # If all_diffusion_coefficients is empty, it means no data was found for this force field.
    if not all_diffusion_coefficients:
        print(f"Warning: No data calculated for force field '{Y_LABEL[i]}'. It will be skipped in the plot.")
        averages_across_FFs.append(np.nan)
        std_devs_across_FFs.append(np.nan)
        all_across_FFs.append([])
    else:
        # Calculate and store the average and standard deviation for the current force field.
        average_coeffs = np.mean(all_diffusion_coefficients)
        std_dev_coeffs = np.std(all_diffusion_coefficients)
        averages_across_FFs.append(average_coeffs)
        std_devs_across_FFs.append(std_dev_coeffs)
        all_across_FFs.append(all_diffusion_coefficients)
        print(f"{Y_LABEL[i]} Mean D_coeff: {average_coeffs:.5f}")
        print(f"{Y_LABEL[i]} Std Dev D_coeff: {std_dev_coeffs:.5f}")

# --- Plotting Section ---

# Create the plot.
fig, ax = plt.subplots(figsize=(6, 4))

# Loop through the results for each force field to plot the data.
for i, folder_data in enumerate(all_across_FFs):
    # Skip plotting for force fields with no data.
    if not folder_data:
        continue

    # Plot all individual diffusion coefficients as semi-transparent points.
    ax.scatter([Y_LABEL[i]] * len(folder_data), folder_data, color=COLOURS[i], alpha=0.3, label=Y_LABEL[i])
    # Plot the mean diffusion coefficient as a distinct black marker.
    ax.scatter(Y_LABEL[i], averages_across_FFs[i], color='black', marker='^')

# --- Add experimental values ---
# Convert units: 1 μm^2/s = 1e-8 cm^2/s. Plot units are 1e-5 cm^2/s.
# Conversion factor = 1e-8 / 1e-5 = 1e-3
conversion_factor = 1e-3

# Ecotin experimental value: 2.6 ± 1.2 μm^2/s
ecotin_exp_mean = 2.6 * conversion_factor
ecotin_exp_std = 1.2 * conversion_factor

# GFP experimental value: 7.7 ± 2.5 μm^2/s
gfp_exp_mean = 7.7 * conversion_factor
gfp_exp_std = 2.5 * conversion_factor

# Plot the Ecotin mean experimental value as a horizontal dashed line
ax.axhline(y=ecotin_exp_mean, color='green', linestyle='--', linewidth=2)
# Plot the Ecotin standard deviation as a shaded region
ax.axhspan(ecotin_exp_mean - ecotin_exp_std, ecotin_exp_mean + ecotin_exp_std, color='green', alpha=0.2)

# Plot the GFP mean experimental value as a horizontal dotted line
ax.axhline(y=gfp_exp_mean, color='magenta', linestyle=':', linewidth=2)
# Plot the GFP standard deviation as a shaded region
ax.axhspan(gfp_exp_mean - gfp_exp_std, gfp_exp_mean + gfp_exp_std, color='magenta', alpha=0.2)

# --- Legend Handling ---
# Get handles from the scatter plots
handles, labels = ax.get_legend_handles_labels()
# Create manual handles for the markers/lines not automatically labeled
mean_marker = plt.Line2D([], [], color='black', marker='^', linestyle='None', label='Mean (in silico)')
ecotin_exp_line = plt.Line2D([], [], color='green', linestyle='--', label='periplasmic GFP (in vivo)')
gfp_exp_line = plt.Line2D([], [], color='magenta', linestyle=':', label='cytoplasmic GFP (in vivo)')
# Add the manual handles
handles.extend([mean_marker, ecotin_exp_line, gfp_exp_line])
# Create the legend
ax.legend(handles=handles, loc='center left', bbox_to_anchor=(1, 0.5))

# Set plot titles and labels.
plt.ylabel('D (1e-5 cm^2/s)')
plt.title('Diffusion Coefficients of Ecotin')
plt.xticks(rotation=45)
plt.ylim(0, 0.10)
# Adjust layout to make space for the legend on the right
plt.tight_layout(rect=[0, 0, 0.85, 1])
plt.show()
