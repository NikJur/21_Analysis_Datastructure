import os
import numpy as np
import matplotlib.pyplot as plt

# Specify the folder path
folder_path = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1ba2_A_AMBER/Take_1/'

# List of filenames
filenames = [os.path.join(folder_path, f'diff_RbsB_{i*100000}_{(i+1)*100000}.xvg') for i in range(10)]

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
            msd.append(float(data[1]))          # 1 = RbsB, 2 = SpeA, 3 = FkpA                               ########################
    return tau, msd

# Read data from each file
for filename in filenames:
    tau, msd = parse_file(filename)
    if time is None:
        time = tau  # Set the time array from the first file
    if len(time) == len(msd):
        msd_data.append(msd)  # Append only if lengths match
    else:
        print(f"Warning: Length mismatch in file {filename} (time: {len(time)}, msd: {len(msd)})")

# Plotting
plt.figure(figsize=(6, 4))
for msd in msd_data:
    plt.plot(time, msd)

# Highlight the region 20-40 ns
plt.axvspan(20, 40, color='gray', alpha=0.3)

# Labeling the plot
plt.xlabel(r'$\tau$ (ns)')
plt.ylabel('MSD (nm$^2$)')
plt.title('M2 (PW)')
plt.xlim(0, 100)
plt.ylim(0, 0.09)

# Show the plot
plt.show()