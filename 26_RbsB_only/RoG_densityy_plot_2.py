import os
import numpy as np
import matplotlib.pyplot as plt

"""
This script is designed for a highly specific analysis and visualization
of Radius of Gyration (RoG) data for the '2DRI_withRibose' protein
simulated with AMBER and CHARMM force fields.

Its primary goal is to compare the RoG density distributions of specific
terminal simulation segments against the combined 'rest' of the simulation
data from various replicates.

Key operations performed:
1.  **Data Loading**: Reads RoG data from GROMACS '.xvg' files, specifically
    'RbsB_gyrate.xvg', skipping header information.
2.  **Specific Data Slicing and Aggregation**:
    * For the '2DRI_withRibose' protein, it accesses data from 'Take_7' and 'Take_1'
        simulation replicates.
    * It extracts the last 200 nanoseconds (ns) from the 'Take_7' run.
    * It extracts the last 600 ns from the 'Take_1' run.
    * It constructs 'rest' datasets by combining the initial portions of 'Take_7'
        (first 800 ns) with data from 'Take_1' through 'Take_6' replicates.
    * Similarly, it constructs 'rest' datasets for 'Take_1' (first 400 ns)
        combined with data from 'Take_2' through 'Take_7' replicates.
3.  **Density Plotting**: Generates 2x2 grid plots for direct comparison:
    * Top-left: RoG density for 'Take_7 Last 200 ns' (using AMBER data).
    * Bottom-left: RoG density for 'Rest (Take_7 First 800 ns + Take_1-6)' (using AMBER data).
    * Top-right: RoG density for 'Take_1 Last 600 ns' (using CHARMM data).
    * Bottom-right: RoG density for 'Rest (Take_1 First 400 ns + Take_2-7)' (using CHARMM data).
    * All plots include dashed horizontal lines indicating known X-ray structure RoG values for reference.
4.  **Output**: Saves the comparison plot as 'RoG_Take7_Take1_vs_Rest.png'.

This script is particularly useful for assessing the convergence and stability
of specific simulation runs by comparing their final states to the broader
ensemble of collected data from multiple replicates.
"""


# Load the RoG data from the xvg file
def load_rog_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)


# Plot the RoG density for a specific dataset
def plot_rog_density(ax, data, color, label):
    if data is None or len(data) == 0:
        return

    rog_values = data[:, 1]
    bin_range = (np.min(rog_values), np.max(rog_values))
    ax.hist(rog_values, bins=30, density=True, alpha=0.7, label=label, color=color, range=bin_range)

    # Add dashed horizontal lines at X-ray structure values
    ax.axvline(2.0891, color='purple', linestyle='--')
    ax.axvline(2.0480, color='green', linestyle='--')
    ax.axvline(2.0214, color='yellow', linestyle='--')
    ax.axvline(1.9217, color='red', linestyle='--')

    ax.set_xlabel('Radius of Gyration (nm)', fontsize=12)
    ax.set_ylabel('Density', fontsize=12)
    ax.set_xlim(1.85, 2.20)
    ax.set_ylim(0, 55.0)
    ax.set_yticks(np.arange(0, 55, 10))
    ax.set_xticks(np.arange(1.85, 2.25, 0.10))
    ax.tick_params(axis='both', which='major', labelsize=10)
    ax.grid(True)
    ax.set_box_aspect(1 / 1.5)


# Create a density plot for the last 200 ns of Take_7 vs the rest, and last 600 ns of Take_1 vs the rest
def plot_take7_take1_vs_rest(take7_last_200, rest_take7, take1_last_600, rest_take1):
    fig, axes = plt.subplots(2, 2, figsize=(15, 12), dpi=600)

    plot_rog_density(axes[0, 0], take7_last_200, 'blue', 'Take_7 (Last 200 ns)')
    plot_rog_density(axes[1, 0], rest_take7, 'red', 'Take_7 (First 800 ns) + Take_1-6')

    plot_rog_density(axes[0, 1], take1_last_600, 'green', 'Take_1 (Last 600 ns)')
    plot_rog_density(axes[1, 1], rest_take1, 'orange', 'Take_1 (First 400 ns) + Take_2-7')

    axes[0, 0].set_title('Take_7 Last 200 ns')
    axes[1, 0].set_title('Rest (Take_7 First 800 ns + Take_1-6)')
    axes[0, 1].set_title('Take_1 Last 600 ns')
    axes[1, 1].set_title('Rest (Take_1 First 400 ns + Take_2-7)')

    plt.subplots_adjust(hspace=0.4, wspace=0.3)
    plt.savefig("RoG_Take7_Take1_vs_Rest.png")
    plt.close()
    print("Comparison plot saved as RoG_Take7_Take1_vs_Rest.png")


# Main function to collect and process data
def main():
    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only"
    protein_name = "2DRI_withRibose"
    force_fields = ["AMBER", "CHARMM"]
    take7_last_200 = {}
    rest_take7 = {}
    take1_last_600 = {}
    rest_take1 = {}

    for force_field in force_fields:
        take7_last_200[force_field] = None
        rest_take7[force_field] = []
        take1_last_600[force_field] = None
        rest_take1[force_field] = []

        take7_dir = os.path.join(base_dir, f"{protein_name}_{force_field}", "Take_7")
        take7_file = os.path.join(take7_dir, "RbsB_gyrate.xvg")

        if os.path.exists(take7_file):
            data = load_rog_data(take7_file)
            if data is not None and len(data) >= 800:
                take7_last_200[force_field] = data[800:]
                rest_take7[force_field].append(data[:800])

        take1_dir = os.path.join(base_dir, f"{protein_name}_{force_field}", "Take_1")
        take1_file = os.path.join(take1_dir, "RbsB_gyrate.xvg")

        if os.path.exists(take1_file):
            data = load_rog_data(take1_file)
            if data is not None and len(data) >= 400:
                take1_last_600[force_field] = data[400:]
                rest_take1[force_field].append(data[:400])

        for i in range(2, 7):  # Take_2 to Take_6 for rest_take1
            take_dir = os.path.join(base_dir, f"{protein_name}_{force_field}", f"Take_{i}")
            take_file = os.path.join(take_dir, "RbsB_gyrate.xvg")
            if os.path.exists(take_file):
                data = load_rog_data(take_file)
                if data is not None:
                    rest_take1[force_field].append(data)

        rest_take7[force_field] = np.vstack(rest_take7[force_field]) if rest_take7[force_field] else None
        rest_take1[force_field] = np.vstack(rest_take1[force_field]) if rest_take1[force_field] else None

    if all([take7_last_200[ff] is not None and rest_take7[ff] is not None and take1_last_600[ff] is not None and
            rest_take1[ff] is not None for ff in force_fields]):
        plot_take7_take1_vs_rest(take7_last_200["AMBER"], rest_take7["AMBER"], take1_last_600["CHARMM"],
                                 rest_take1["CHARMM"])
    else:
        print("Data for Take_7 or Take_1 is missing!")


if __name__ == "__main__":
    main()
