import numpy as np
import matplotlib.pyplot as plt
import os

def read_xvg(filepath):
    """Read .xvg file and extract phi/psi angles."""
    phi, psi = [], []
    with open(filepath, "r") as file:
        for line in file:
            if line.startswith(('#', '@')):
                continue  # Skip comments and metadata
            values = line.split()
            if len(values) >= 2:
                phi.append(float(values[0]))
                psi.append(float(values[1]))
    return np.array(phi), np.array(psi)

def get_all_xvg_data(base_folder):
    """Find all Take_* directories and combine .xvg data."""
    all_phi, all_psi = [], []
    for take_folder in sorted(os.listdir(base_folder)):
        take_path = os.path.join(base_folder, take_folder)
        if os.path.isdir(take_path) and take_folder.startswith("Take_"):
            xvg_file = os.path.join(take_path, "RbsB_rama.xvg")
            if os.path.exists(xvg_file):
                phi, psi = read_xvg(xvg_file)
                all_phi.append(phi)
                all_psi.append(psi)
    if all_phi:
        return np.concatenate(all_phi), np.concatenate(all_psi)
    else:
        return np.array([]), np.array([])

# Base directories
base_dirs = {
    "AMBER19SB": "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1ba2_A_AMBER",
    "CHARMM36m": "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/1ba2_A_CHARMM",
}

# Read and combine data
combined_data = {}
for ff_name, ff_path in base_dirs.items():
    phi, psi = get_all_xvg_data(ff_path)
    combined_data[ff_name] = (phi, psi)

# Plot Ramachandran maps
plt.figure(figsize=(12, 5))

# AMBER plot
if len(combined_data["AMBER19SB"][0]) > 0:
    plt.subplot(1, 2, 1)
    plt.hist2d(*combined_data["AMBER19SB"], bins=100, range=[[-180, 180], [-180, 180]], cmap="Reds", density=True)
    plt.colorbar(label="Density")
    plt.title("Ramachandran Plot - AMBER19SB")
    plt.xlabel("Phi (ϕ) Angle")
    plt.ylabel("Psi (ψ) Angle")

# CHARMM plot
if len(combined_data["CHARMM36m"][0]) > 0:
    plt.subplot(1, 2, 2)
    plt.hist2d(*combined_data["CHARMM36m"], bins=100, range=[[-180, 180], [-180, 180]], cmap="Blues", density=True)
    plt.colorbar(label="Density")
    plt.title("Ramachandran Plot - CHARMM36m")
    plt.xlabel("Phi (ϕ) Angle")
    plt.ylabel("Psi (ψ) Angle")

plt.tight_layout()
plt.show()
