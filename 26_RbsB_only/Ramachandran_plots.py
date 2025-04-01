import numpy as np
import matplotlib.pyplot as plt
import os


def print_similarity(hist_data):
    """Print similarity measures (correlation) between force field pairs."""
    fields = list(hist_data.keys())
    for i in range(len(fields)):
        for j in range(i + 1, len(fields)):
            phi1, psi1 = hist_data[fields[i]]
            phi2, psi2 = hist_data[fields[j]]

            # Calculate Pearson correlation
            corr_phi = np.corrcoef(phi1, phi2)[0, 1]
            corr_psi = np.corrcoef(psi1, psi2)[0, 1]

            print(f"Correlation between {fields[i]} and {fields[j]}:")
            print(f"  Phi Correlation: {corr_phi:.3f}")
            print(f"  Psi Correlation: {corr_psi:.3f}")
            print("-" * 40)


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


# Base directory
base_dirs = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/"

# Force Fields and Protein Structures
ForceFields = ["AMBER", "CHARMM", "SIRAH"]
protein_structures = ["1ba2_A", "1ba2_B", "1urp_actual", "2DRI", "2DRI_withRibose", "AF"]

# Read and combine data for each structure and force field
combined_data = {}
for protein in protein_structures:
    combined_data[protein] = {}
    for field in ForceFields:
        protein_field_dir = os.path.join(base_dirs, f"{protein}_{field}")
        phi, psi = get_all_xvg_data(protein_field_dir)
        combined_data[protein][field] = (phi, psi)

# Plot Ramachandran maps with a difference plot in the 4th column
fig, axes = plt.subplots(len(protein_structures), 3, figsize=(16, 18), dpi=600)

for i, protein in enumerate(protein_structures):
    hist_data = {}
    for j, field in enumerate(ForceFields):
        ax = axes[i, j]
        phi, psi = combined_data[protein][field]
        if len(phi) > 0:
            ax.scatter(phi, psi, s=1, alpha=0.3, color="blue")  # Scatter plot instead of histogram
            hist_data[field] = (phi, psi)

        # Set axis labels and ticks
        ax.set_xlabel("Phi (ϕ) Angle", fontsize=14)
        ax.set_ylabel("Psi (ψ) Angle", fontsize=14)
        ax.set_xticks([-180, -90, 0, 90, 180])
        ax.set_yticks([-180, -90, 0, 90, 180])
        ax.set_aspect('equal')  # Force square aspect ratio
        fig.patch.set_alpha(0)
        for ax in axes.flat:
            ax.set_facecolor("none")

    # Print similarity measures after collecting data for all fields of the protein
    if hist_data:
        print(f"Similarity measures for protein {protein}:")
        print_similarity(hist_data)

    # # Compute the difference between AMBER and CHARMM using contour
    # if "AMBER" in hist_data and "CHARMM" in hist_data:
    #     diff_ax = axes[i, 3]
    #     phi_amber, psi_amber = hist_data["AMBER"]
    #     phi_charmm, psi_charmm = hist_data["CHARMM"]
    #
    #     # Compute 2D histogram densities
    #     bins = [np.linspace(-180, 180, 500), np.linspace(-180, 180, 500)]
    #     density_amber, _, _ = np.histogram2d(phi_amber, psi_amber, bins=bins)
    #     density_charmm, _, _ = np.histogram2d(phi_charmm, psi_charmm, bins=bins)
    #
    #     # Compute difference
    #     density_diff = density_amber - density_charmm
    #
    #     # Create contour plot
    #     X, Y = np.meshgrid(bins[0][:-1], bins[1][:-1])
    #     contour = diff_ax.contourf(X, Y, density_diff.T, levels=20, cmap='coolwarm', vmin=-np.max(abs(density_diff)),
    #                                vmax=np.max(abs(density_diff)))
    #
    #     fig.colorbar(contour, ax=diff_ax, label="AMBER minus CHARMM")
    #     diff_ax.set_xlabel("Phi (ϕ) Angle", fontsize=14)
    #     diff_ax.set_ylabel("Psi (ψ) Angle", fontsize=14)
    #     diff_ax.set_xticks([-180, -90, 0, 90, 180])
    #     diff_ax.set_yticks([-180, -90, 0, 90, 180])
    #     # diff_ax.set_title("Density Difference")

print(f"Aspect: {ax.get_aspect()}, Facecolor: {ax.get_facecolor()}")

plt.tight_layout()
plt.savefig(
    "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/Ramachandran_collage_diff.png",
    dpi=600)
print("Figure saved at /ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/Ramachandran_collage_diff.png")