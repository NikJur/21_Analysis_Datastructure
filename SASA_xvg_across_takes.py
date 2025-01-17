import os
import numpy as np
import matplotlib.pyplot as plt

# List of folders
folders_RbsB = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/RbsB_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/RbsB_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/RbsB_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/RbsB_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/RbsB_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/RbsB_across_takes/SASA_results/"
]

folders_SpeA = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/SpeA_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/SpeA_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/SpeA_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/SpeA_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/SpeA_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/SpeA_across_takes/SASA_results/"
]

folders_FkpA = [
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/FkpA_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/FkpA_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/FkpA_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/9_Martini3/3_303K/FkpA_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/3_303K/FkpA_across_takes/SASA_results/",
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/11_Martini2_PW/3_303K/FkpA_across_takes/SASA_results/"
]

#### change these two gloabl variables!!###############################################################################################
protein_name = "FkpA"
folders = folders_FkpA

# Define the number of points to plot
num_points = 400

y_label = ["AMBER", "CHARMM", "SIRAH", "M3", "M2", "M2 (PW)"]

# Function to load xvg files and calculate average and standard deviation
def load_xvg_files(directory):
    dataframes = []
    for i in range(1, 6):
        filename = f"{protein_name}_SASA_{i}.xvg"
        filepath = os.path.join(directory, filename)
        if os.path.exists(filepath):
            data = np.loadtxt(filepath, comments=['@', '#'])
            time = data[:, 0]
            area = data[:, 1]
            dataframes.append((time, area))
        else:
            print(f"File {filename} not found.")
    return dataframes

def plot_6x1_mean_STD_PLOT1():
    # Create subplots
    fig, axs = plt.subplots(6, 1, figsize=(6, 5), sharex=True)#, sharey=True)

    # Iterate over folders
    for i, folder in enumerate(folders):
        # Load xvg files and extract time and area data
        dataframes = load_xvg_files(folder)

        # Initialize arrays to accumulate area data
        all_area_data = []

        # Iterate over dataframes to accumulate area data
        for time, area in dataframes:
            all_area_data.append(area)

        # Convert area data to numpy array for easier calculations
        all_area_data = np.array(all_area_data)

        # Calculate mean and standard deviation across replicas for each time point
        mean_area = np.mean(all_area_data, axis=0)
        std_area = np.std(all_area_data, axis=0)

        # Downsampling data to 100 evenly spaced points
        time_downsampled = np.linspace(time[0], time[-1], num_points)
        mean_area_downsampled = np.interp(time_downsampled, time, mean_area)
        std_area_downsampled = np.interp(time_downsampled, time, std_area)

        # Convert time to nanoseconds
        time_ns = time_downsampled / 1000.0  # Conversion from picoseconds to nanoseconds

        # Plot average curve with standard deviation
        axs[i].plot(time_ns, mean_area_downsampled, label="Mean")
        axs[i].fill_between(time_ns, mean_area_downsampled - std_area_downsampled, mean_area_downsampled + std_area_downsampled, alpha=0.3)

        # Set labels for each subplot
        axs[i].set_ylabel(y_label[i])

        # # Set y-axis limits for the first three and last three subplots
        # if i < 3:
        #     axs[i].set_ylim([100, 150])  # Adjust the limits as needed
        # else:
        #     axs[i].set_ylim([150, 200])  # Adjust the limits as needed

    # Set common label and title
    axs[-1].set_xlabel("Time (ns)")
    plt.suptitle("Average SASA vs. Time with Standard Deviation")

    # Adjust layout
    plt.tight_layout(rect=[0, 0, 1, 0.97])  # Adjust layout to make room for the common title
    plt.show()
    return None

###############################PLOT 2###################################################################################
########################################################################################################################
def onePlot_1x6_mean_SD_PLOT2():
    # Create a separate plot for the second plot
    fig2, ax2 = plt.subplots(figsize=(6, 4))

    # Iterate over folders for the second plot
    for i, folder in enumerate(folders):
        # Load xvg files and extract time and area data
        dataframes = load_xvg_files(folder)

        # Initialize arrays to accumulate area data
        all_area_data = []

        # Iterate over dataframes to accumulate area data
        for time, area in dataframes:
            all_area_data.append(area)

        # Convert area data to numpy array for easier calculations
        all_area_data = np.array(all_area_data)

        # Calculate mean and standard deviation across replicas for each time point
        mean_area = np.mean(all_area_data, axis=0)
        std_area = np.std(all_area_data, axis=0)

        # Downsampling data to 100 evenly spaced points
        time_downsampled = np.linspace(time[0], time[-1], num_points)
        mean_area_downsampled = np.interp(time_downsampled, time, mean_area)
        std_area_downsampled = np.interp(time_downsampled, time, std_area)

        # Calculate overall mean and standard deviation for the force field
        overall_mean = np.mean(mean_area_downsampled)
        overall_std = np.mean(std_area_downsampled)

        # Print the average and SD for each force field (folder)
        print(f"Force field {folder}: Mean = {overall_mean:.2f}, SD = {overall_std:.2f}")

        # Convert time to nanoseconds
        time_ns = time_downsampled / 1000.0  # Conversion from picoseconds to nanoseconds

        # Plot all curves with different colors and labels
        if i < 3:
            ax2.plot(time_ns, mean_area_downsampled, label=y_label[i])
        else:
            ax2.plot(time_ns, mean_area_downsampled, label=y_label[i], linestyle='dotted')
        ax2.fill_between(time_ns, mean_area_downsampled - std_area_downsampled, mean_area_downsampled + std_area_downsampled, alpha=0.3)

    # Set labels and title for the second plot
    ax2.set_xlabel("Time (ns)")
    ax2.set_ylabel(f"Average SASA ($\mathrm{{\AA}}^2$)")
    ax2.set_title("Average SASA vs. Time for " + protein_name)

    # Add legend to the second plot with one column to the right of the figure
    ax2.legend(ncol=1, loc='center left', bbox_to_anchor=(1, 0.5))

    # Show both plots
    plt.show()
    return None

########################################################################################################################
########################################plot 3 #########################################################################
def onePlot_ALL_curves_1x6PLOT3():
    # Create a separate plot for the third plot
    fig3, ax3 = plt.subplots(figsize=(6, 4))

    # Initialize a dictionary to keep track of plotted legends
    legend_labels = {}

    # Iterate over folders for the third plot
    for i, folder in enumerate(folders):
        # Load xvg files and extract time and area data
        dataframes = load_xvg_files(folder)

        # Determine line style for the curves
        linestyle = '-' if i < 3 else '--'

        # Assigning colors based on FF
        if i == 0:
            color = 'blue'  # For AMBER
        elif i == 1:
            color = 'orange' # CHARMM
        elif i == 2:
            color = 'green'        # SIRAH
        elif i == 3:
            color = 'red' # M3
        elif i == 4:
            color = 'purple'  # M2
        else:
            color = 'brown'  # M2 (PW)

        # Get label for legend
        label = y_label[i]

        # Plot all replicates with same color and label
        for j, (time, area) in enumerate(dataframes):
            # Downsampling data to 100 evenly spaced points
            time_downsampled = np.linspace(time[0], time[-1], num_points)
            area_downsampled = np.interp(time_downsampled, time, area)

            # Convert time to nanoseconds
            time_ns = time_downsampled / 1000.0  # Conversion from picoseconds to nanoseconds

            # Plot all replicates with the same color and label
            if label not in legend_labels:
                line, = ax3.plot(time_ns, area_downsampled, label=label, linestyle=linestyle, color=color)
                legend_labels[label] = line
            else:
                ax3.plot(time_ns, area_downsampled, linestyle=linestyle, color=color)

    # Create legend with only one entry for each unique label
    ax3.legend(legend_labels.values(), legend_labels.keys(), loc='center left', bbox_to_anchor=(1, 0.5), ncol=1)


    # Set labels and title for the third plot
    ax3.set_xlabel("Time (ns)")
    ax3.set_ylabel(f"Average SASA ($\mathrm{{\AA}}^2$)")
    ax3.set_title("SASA vs. Time for " + protein_name + " (All Replicates)")

    # Show all plots
    plt.tight_layout()
    plt.show()
    return None


if __name__ == "__main__":
    # plot_6x1_mean_STD_PLOT1()
    onePlot_1x6_mean_SD_PLOT2()
    # onePlot_ALL_curves_1x6PLOT3()