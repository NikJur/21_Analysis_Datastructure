import MDAnalysis as mda
import numpy as np
import matplotlib.pyplot as plt

def calculate_torsion_angle(ca1, ca2, ca3, ca4):
    """Calculate the torsion angle formed by four points (Cα atoms in this case)."""
    b1 = ca2.position - ca1.position
    b2 = ca3.position - ca2.position
    b3 = ca4.position - ca3.position

    # Normal vectors to the planes formed by b1, b2 and b2, b3
    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)

    # Normalize
    n1 /= np.linalg.norm(n1)
    n2 /= np.linalg.norm(n2)

    # Orthogonal vector to b2 in the plane of n1
    m1 = np.cross(n1, b2 / np.linalg.norm(b2))

    x = np.dot(n1, n2)
    y = np.dot(m1, n2)

    return np.degrees(np.arctan2(y, x))

def calculate_ca_torsions(universe):
    """Calculate the Cα torsion angles for all residues in a universe (single frame)."""
    ca_atoms = universe.select_atoms("name CA or name BB")
    torsions = []

    for i in range(1, len(ca_atoms) - 2):
        torsion_angle = calculate_torsion_angle(ca_atoms[i-1], ca_atoms[i], ca_atoms[i+1], ca_atoms[i+2])
        torsions.append(torsion_angle)

    return np.array(torsions)

def normalize_angle_diff(angle_diff):
    """Normalize angle differences to be within the range [-180, 180] degrees."""
    return (angle_diff + 180) % 360 - 180

# Load the PDB file
u = mda.Universe("AMBER/RbsB_extreme7.pdb")

# Select the Cα atoms once, then calculate torsions for each frame
torsions_frame1 = None
torsions_frame2 = None

for ts in u.trajectory[:2]:  # Iterate over the first two frames
    if ts.frame == 0:
        torsions_frame1 = calculate_ca_torsions(u)
    elif ts.frame == 1:
        torsions_frame2 = calculate_ca_torsions(u)

# Calculate the difference in torsion angles
torsion_diff = torsions_frame2 - torsions_frame1

# Normalize the torsion angle differences
torsion_diff = normalize_angle_diff(torsion_diff)

# Plotting
plt.figure(figsize=(6, 4))

plt.plot(torsion_diff, color='black')
plt.axhline(13, color='blue', linestyle='--')
plt.axhline(-13, color='blue', linestyle='--')

# Set x-axis limits from 0 to 270
plt.xlim(0, 270)

# Adding horizontal lines to indicate regions
plt.hlines(y=-49, xmin=1, xmax=103, color='black')    # Region 1 from 1 to 103
plt.hlines(y=-39, xmin=104, xmax=235, color='black')  # Region 2 from 104 to 235
plt.hlines(y=-49, xmin=236, xmax=264, color='black')  # Region 1 from 236 to 264
plt.hlines(y=-39, xmin=265, xmax=271, color='black')  # Region 2 from 265 to 271
# Adding labels to the regions (1 and 2)
plt.text(x=50, y=-56, s="1", fontsize=12, ha='center')   # Label for the first region
plt.text(x=185, y=-46, s="2", fontsize=12, ha='center')  # Label for the second region
plt.text(x=250, y=-56, s="1", fontsize=12, ha='center')  # Label for the third region
plt.text(x=268, y=-46, s="2", fontsize=12, ha='center')  # Label for the forth region

plt.xlabel("Residue Number")
plt.ylabel(r"$\Delta \ C_{\alpha}$ torsion angle (degrees)")
plt.tight_layout()
plt.show()