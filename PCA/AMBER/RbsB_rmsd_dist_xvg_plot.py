import matplotlib.pyplot as plt
import numpy as np

# Function to read .xvg file and extract the data
def read_xvg(filename):
    rms = []
    counts = []
    with open(filename, 'r') as file:
        for line in file:
            if line.startswith('@') or line.startswith('#'):
                continue  # Skip comments
            data = line.split()
            if len(data) == 2:
                rms.append(float(data[0]) * 10)  # Convert RMS from nm to Å
                counts.append(int(data[1]))
    return rms, counts

# Function to find peaks
def find_peaks(rms, counts):
    peaks_x = []
    peaks_y = []
    for i in range(1, len(counts) - 1):
        if counts[i] > counts[i - 1] and counts[i] > counts[i + 1]:  # Check for local maxima
            peaks_x.append(rms[i])
            peaks_y.append(counts[i])

    # Sort by y-values (counts) to get the highest peaks
    sorted_peaks = sorted(zip(peaks_x, peaks_y), key=lambda x: x[1], reverse=True)
    return sorted_peaks  # Return all found peaks

# Function to calculate standard deviation of RMS values around a peak
def calculate_sd_rms(rms, peak_x, window_size=1000):
    # Find the index of the peak in the rms list
    peak_index = rms.index(peak_x)

    # Define the window range around the peak, making sure indices are integers
    start_index = max(0, peak_index - window_size)
    end_index = min(len(rms) - 1, peak_index + window_size)

    # Extract the rms values in the window around the peak
    window_rms = rms[start_index:end_index + 1]

    # Calculate the standard deviation of the rms values around the peak
    sd_rms = np.std(window_rms)
    return sd_rms

# Function to plot the RMS distribution and find peaks
def plot_RMSD_spread_and_calc_peaks(filename):
    # Read the data from the file
    rms, counts = read_xvg(filename)

    # Find all peaks
    top_peaks = find_peaks(rms, counts)

    # Print the peak information
    for i, (x, y) in enumerate(top_peaks):
        print(f"Peak {i + 1}: RMS = {x}, Counts = {y}")

    # Always calculate and print the standard deviation for the highest peak
    if top_peaks:
        highest_peak_x, highest_peak_y = top_peaks[0]
        sd_rms = calculate_sd_rms(rms, highest_peak_x)
        print(f"Standard deviation of RMS values around the highest peak (RMS = {highest_peak_x}): {sd_rms}")

    # Plot the data
    plt.figure(figsize=(8, 6))
    plt.plot(rms, counts, marker='o', linestyle='-', color='b')
    plt.title("RMS Distribution")
    plt.xlabel("RMS (nm)")
    plt.ylabel("Counts")
    plt.grid(True)

    # Mark the peaks on the plot
    for peak_x, peak_y in top_peaks:
        plt.plot(peak_x, peak_y, marker='x', markersize=10, color='r')
        plt.text(peak_x, peak_y, f"({peak_x:.2f}, {peak_y})", fontsize=10, color='r')

    plt.show()


# New function to plot multiple files on the same plot
def plot_multiple_files(filenames):
    plt.figure(figsize=(6, 4))

    # Define a list of colors to use for each file
    colors = ['b', 'orange', 'g', 'r', 'purple', 'brown']
    labels = ['AMBER', 'CHARMM', 'SIRAH', 'M3', 'M2', 'M2PW']

    for i, filename in enumerate(filenames):
        rms, counts = read_xvg(filename)
        plt.plot(rms, counts, linestyle='-', color=colors[i % len(colors)], label=labels[i % len(labels)])

    # Add plot labels and legend
    plt.title("RMSD Distributions")
    plt.xlabel("RMSD (Å)")
    plt.ylabel("Instances")
    plt.grid(True)
    plt.legend()

    plt.show()


# Main execution
if __name__ == "__main__":
    # File to read for the first function
    filename = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/SIRAH/RbsB_rmsd_dist_old2.xvg'
    plot_RMSD_spread_and_calc_peaks(filename)

    # List of files to plot for the second function
    files_to_plot = [
        '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/AMBER/RbsB_rmsd_dist.xvg',
        '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/CHARMM/RbsB_rmsd_dist.xvg',
        '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/SIRAH/RbsB_rmsd_dist_old2.xvg',
        '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/M3/RbsB_rmsd_dist.xvg',
        '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/M2/RbsB_rmsd_dist.xvg',
        '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/M2PW/RbsB_rmsd_dist.xvg']
    # plot_multiple_files(files_to_plot)