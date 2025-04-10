import os
import numpy as np
import matplotlib.pyplot as plt

# Load the data from the xvg file
def load_rmsd_data(filename):
    data = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith(('@', '#')):  # Skip header lines
                continue
            values = list(map(float, line.split()))
            data.append(values)
    return np.array(data)

# Find the first time step where RMSD exceeds 0.5 nm
def find_first_exceedance(data, threshold=0.5):
    for time_ps, rmsd in data:
        if rmsd > threshold:
            return time_ps / 1000  # Convert to ns
    return None  # If it never exceeds threshold

# Compute the average time to exceed 0.5 nm across all Takes
def compute_average_exceedance(group_data):
    average_exceedance = {}
    for key, takes in group_data.items():
        exceedance_times = []
        for take_data in takes.values():
            exceed_time = find_first_exceedance(take_data)
            if exceed_time is not None:
                exceedance_times.append(exceed_time)
        if exceedance_times:
            average_exceedance[key] = np.mean(exceedance_times)
    return average_exceedance

# Compute the average RMSD and standard deviation across all Takes for the last 500 ns
def compute_last_500ns_rmsd(group_data):
    last_500_rmsd = {}
    for key, takes in group_data.items():
        all_rmsd_values = []
        for take_data in takes.values():
            time_ns = take_data[:, 0] / 1000  # Convert time from ps to ns
            rmsd_values = take_data[:, 1]
            last_500_mask = time_ns >= (max(time_ns) - 500)
            if np.any(last_500_mask):
                all_rmsd_values.append(rmsd_values[last_500_mask])
        if all_rmsd_values:
            concatenated = np.hstack(all_rmsd_values)
            avg_rmsd = np.mean(concatenated)
            std_rmsd = np.std(concatenated)
            last_500_rmsd[key] = (avg_rmsd, std_rmsd)
    return last_500_rmsd

# Plot the RMSD values for a group of sub-subfolders
def plot_rmsd_group(ax, folder_data):
    for subfolder, data in folder_data.items():
        time_us = data[:, 0] / 1e6  # Convert time from ps to µs
        rmsd_total = data[:, 1]
        ax.plot(time_us, rmsd_total)

    # Add dashed horizontal lines at X-ray structure values
    ax.axhline(0.6137, color='purple', linestyle='--')
    ax.axhline(0.4827, color='green', linestyle='--')
    ax.axhline(0.4053, color='yellow', linestyle='--')
    ax.axhline(0.0676, color='red', linestyle='--')

    ax.set_xlabel('Time (µs)', fontsize=14)
    ax.set_ylabel('RMSD (nm)', fontsize=14)
    ax.set_xticks(np.arange(0, max(time_us) + 0.1, 0.2))  # Set x ticks every 0.2 µs
    ax.set_yticks(np.arange(0.0, 1.1, 0.2))  # Set y ticks every 0.2
    ax.set_ylim(0, 1.0)  # Set y-axis range
    ax.tick_params(axis='both', which='major', labelsize=12)
    ax.grid(True)
    ax.set_box_aspect(1/1.5)  # Make the subplot more square

# Create a big grid for all the plots
def plot_all_groups_in_grid(group_data):
    fig, axes = plt.subplots(6, 3, figsize=(18, 18), dpi=600)
    axes = axes.ravel()

    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    for i, protein in enumerate(row_order):
        for j, field in enumerate(col_order):
            ax = axes[i * 3 + j]

            key = (field, protein)
            if key in group_data:
                plot_rmsd_group(ax, group_data[key])  # Ensure correct matching

    plt.subplots_adjust(hspace=0.5, wspace=0.2)  # Increase spacing between subplots
    plt.savefig("RMSD_grid_plot.png")
    plt.close()
    print("Grid plot saved as RMSD_grid_plot.png")


def main():
    base_dir = '.'  # Base directory to start looking for subfolders
    group_data = {}

    # Define the expected row and column structure
    row_order = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]
    col_order = ["AMBER", "CHARMM", "SIRAH"]

    # Traverse the directory structure
    for root, dirs, files in os.walk(base_dir):
        for file in files:
            if file == "RbsB_rmsd.xvg":
                parent_folder = os.path.basename(os.path.dirname(root))  # Ex: "AMBER"
                subfolder_name = os.path.basename(root)  # Ex: "Take_1"

                # Extract protein and force field names from the parent folder
                parts = parent_folder.split('_')
                if len(parts) < 2:
                    continue  # Skip folders that don't match expected naming

                protein, force_field = '_'.join(parts[:-1]), parts[-1]  # Split correctly

                # Ensure the keys match the order from the RoG script
                if protein not in row_order or force_field not in col_order:
                    continue  # Ignore unexpected folders

                filepath = os.path.join(root, file)

                if (force_field, protein) not in group_data:
                    group_data[(force_field, protein)] = {}

                data = load_rmsd_data(filepath)
                group_data[(force_field, protein)][subfolder_name] = data

                # Find and print the first time RMSD exceeds 0.5
                exceed_time = find_first_exceedance(data)
                if exceed_time is not None:
                    print(f"{protein} {force_field} {subfolder_name}: RMSD exceeded 0.5 nm at {exceed_time:.2f} ns")
                else:
                    print(f"{protein} {force_field} {subfolder_name}: RMSD never exceeded 0.5 nm")
    print("--------------------------------------------------------")
    # Compute and print the average exceedance time across all Takes
    average_exceedance = compute_average_exceedance(group_data)
    for (force_field, protein), avg_time in average_exceedance.items():
        print(f"{protein} {force_field}: Average time to exceed 0.5 nm = {avg_time:.2f} ns")
    print("---------------------------------------------------------")


    # Compute and print the average RMSD of the last 500 ns
    last_500_rmsd = compute_last_500ns_rmsd(group_data)
    for (force_field, protein), (avg_rmsd, std_rmsd) in last_500_rmsd.items():
        print(f"{protein} {force_field}: Average RMSD over last 500 ns = {avg_rmsd:.4f} nm (SD = {std_rmsd:.4f})")

    # Plot all groups in a grid
    plot_all_groups_in_grid(group_data)


if __name__ == "__main__":
    main()
