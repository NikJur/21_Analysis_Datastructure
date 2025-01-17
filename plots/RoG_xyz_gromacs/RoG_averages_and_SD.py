import os
import numpy as np

# Define the proteins and folders
proteins = ["RbsB", "SpeA", "FkpA"]
folders = ["AMBER", "CHARMM", "SIRAH", "M3", "M2", "M2PW"]


# Function to read .xvg files and extract data
def read_xvg(file_path):
    time_data = []
    total_rg = []
    rg_x = []
    rg_y = []
    rg_z = []

    with open(file_path, 'r') as file:
        for line in file:
            if not line.startswith(("#", "@")):
                parts = line.split()
                time_data.append(float(parts[0]))
                total_rg.append(float(parts[1]))
                rg_x.append(float(parts[2]))
                rg_y.append(float(parts[3]))
                rg_z.append(float(parts[4]))

    return np.array(total_rg), np.array(rg_x), np.array(rg_y), np.array(rg_z)


# Function to calculate overall average and SD for each protein
def calculate_averages():
    for protein in proteins:
        total_rg_all = []
        rg_x_all = []
        rg_y_all = []
        rg_z_all = []

        for folder in folders:
            for take in range(1, 6):  # For Takes 1 to 5
                file_path = os.path.join(folder, f"{protein}_gyrate_Take_{take}.xvg")
                if os.path.exists(file_path):
                    total_rg, rg_x, rg_y, rg_z = read_xvg(file_path)
                    total_rg_all.append(total_rg)
                    rg_x_all.append(rg_x)
                    rg_y_all.append(rg_y)
                    rg_z_all.append(rg_z)

        # Convert lists to NumPy arrays
        total_rg_all = np.concatenate(total_rg_all)
        rg_x_all = np.concatenate(rg_x_all)
        rg_y_all = np.concatenate(rg_y_all)
        rg_z_all = np.concatenate(rg_z_all)

        # Calculate overall average and SD
        overall_mean = np.mean(total_rg_all)
        overall_sd = np.std(total_rg_all)

        x_mean = np.mean(rg_x_all)
        x_sd = np.std(rg_x_all)

        y_mean = np.mean(rg_y_all)
        y_sd = np.std(rg_y_all)

        z_mean = np.mean(rg_z_all)
        z_sd = np.std(rg_z_all)

        # Print results
        print(f"Protein: {protein}")
        print(f"  Overall Rg: Mean = {overall_mean:.4f}, SD = {overall_sd:.4f}")
        print(f"  Rg X: Mean = {x_mean:.4f}, SD = {x_sd:.4f}")
        print(f"  Rg Y: Mean = {y_mean:.4f}, SD = {y_sd:.4f}")
        print(f"  Rg Z: Mean = {z_mean:.4f}, SD = {z_sd:.4f}\n")


if __name__ == "__main__":
    calculate_averages()
