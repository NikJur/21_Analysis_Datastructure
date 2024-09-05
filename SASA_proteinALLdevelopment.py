import os
import numpy as np
import matplotlib.pyplot as plt

# List of folders
FOLDERS = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/"
]

Y_LABEL = ["AMBER", "CHARMM", "SIRAH", "M3", "M2", "M2 (PW)"]

def load_xvg_files(directory):
    dataframes = []
    for i in range(1, 6):
        filepath = os.path.join(directory, f"Take_{i}/SASA_results/protein_total_SASA.xvg")

        if os.path.exists(filepath):
            data = np.loadtxt(filepath, comments=['@', '#'])
            time = data[:, 0]
            area = data[:, 1]
            dataframes.append((time, area))
        else:
            print(f"File {filepath} not found.")
    return dataframes

def plot_1_normalised_curves():
    plt.figure(figsize=(6, 4))

    for idx, folder in enumerate(FOLDERS):
        dataframes = load_xvg_files(folder)
        normalized_curves = []

        for time, area in dataframes:
            normalized_area = area / area[0]
            normalized_curves.append(normalized_area)

        # Convert list of arrays to 2D numpy array for easier averaging
        normalized_curves = np.array(normalized_curves)

        # Compute the average and standard deviation
        avg_curve = np.mean(normalized_curves, axis=0)
        std_curve = np.std(normalized_curves, axis=0)


        # Calculate mean and standard deviation across the entire simulation time
        mean_over_simulation = np.mean(normalized_curves)
        std_over_simulation = np.std(normalized_curves)

        # Print the mean and standard deviation
        print(f'Mean normalized SASA for {Y_LABEL[idx]}: {mean_over_simulation:.4f}')
        print(f'SD normalized SASA for {Y_LABEL[idx]}: {std_over_simulation:.4f}')

        # Choose line style
        linestyle = 'dotted' if idx >= 3 else 'solid'

        # Plotting the average curve with standard deviation as error bars
        plt.plot(time/1000, avg_curve, label=Y_LABEL[idx], linestyle=linestyle)
        plt.fill_between(time/1000, avg_curve - std_curve, avg_curve + std_curve, alpha=0.2)

    plt.xlabel("Time (ns)")
    plt.ylabel("Normalised SASA")
    # Move legend to the right of the figure
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    plt.grid(True)


    plt.show()


plot_1_normalised_curves()
