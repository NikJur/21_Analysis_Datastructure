import MDAnalysis as mda
import numpy as np
import matplotlib.pyplot as plt
from MDAnalysis.analysis.align import AlignTraj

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

def find_highest_torsion_diff(pdb_ref, xtc_traj, hinge_regions):
    """Find the frame pair with the highest combined absolute torsion difference in hinge regions."""
    # Load the trajectory
    universe = mda.Universe(pdb_ref, xtc_traj)

    # Align the trajectory to the reference structure
    AlignTraj(universe, universe, select="name CA", in_memory=True).run()

    # Store torsion angles for all frames
    torsion_angles = []
    for ts in universe.trajectory:
        torsion_angles.append(calculate_ca_torsions(universe))

    torsion_angles = np.array(torsion_angles)

    # Find the frame pair with the highest combined absolute difference in hinge regions
    num_frames = len(torsion_angles)
    max_score = -np.inf
    best_frames = (0, 0)
    best_diff = None

    for i in range(num_frames - 1):
        for j in range(i + 1, num_frames):
            # Calculate absolute differences for hinge regions
            torsion_diff = normalize_angle_diff(torsion_angles[j] - torsion_angles[i])
            abs_diff = np.abs(torsion_diff)

            combined_score = sum(np.sum(abs_diff[start:end]) for start, end in hinge_regions)

            if combined_score > max_score:
                max_score = combined_score
                best_frames = (i, j)
                best_diff = torsion_diff  # Save the raw difference, not absolute difference

    return best_frames, best_diff, max_score

def plot_torsion_difference(torsion_diff, best_frames, hinge_regions):
    """Plot the torsion angle difference for the best frame pair."""
    padded_torsion_diff = np.concatenate([[0], torsion_diff, [0, 0]])

    plt.figure(figsize=(8, 5))
    plt.plot(padded_torsion_diff, label=f"Frame {best_frames[0]} vs Frame {best_frames[1]}", color="black")
    plt.axhline(0, color='red', linestyle='--', label="Zero Line")

    plt.axhline(13, color='blue', linestyle='--')
    plt.axhline(-13, color='blue', linestyle='--')

    # Adding horizontal lines to indicate regions
    plt.hlines(y=-49, xmin=1, xmax=103, color='black')  # Region 1 from 1 to 103
    plt.hlines(y=-39, xmin=104, xmax=235, color='black')  # Region 2 from 104 to 235
    plt.hlines(y=-49, xmin=236, xmax=264, color='black')  # Region 1 from 236 to 264
    plt.hlines(y=-39, xmin=265, xmax=271, color='black')  # Region 2 from 265 to 271
    # Adding labels to the regions (1 and 2)
    plt.text(x=50, y=-56, s="1", fontsize=12, ha='center')  # Label for the first region
    plt.text(x=185, y=-46, s="2", fontsize=12, ha='center')  # Label for the second region
    plt.text(x=250, y=-56, s="1", fontsize=12, ha='center')  # Label for the third region
    plt.text(x=268, y=-46, s="2", fontsize=12, ha='center')  # Label for the forth region

    # Highlight hinge regions
    for start, end in hinge_regions:
        plt.axvspan(start, end, color="yellow", alpha=0.3, label="Hinge Region")

    plt.title("C-alpha Torsion Angle Difference (Best Frame Pair)")
    plt.xlabel("Residue Number")
    plt.ylabel(r"$\Delta \, C_{\alpha}$ Torsion Angle (degrees)")
    plt.legend()
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    pdb_ref = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/AF_AMBER/Take_1/md_0_1002ns.pdb"  # Replace with your reference PDB file
    xtc_traj = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/26_RbsB_only/AF_AMBER/Take_1/md_noWater_PBC_unwrapped_1000FRAMES.xtc"  # Replace with your trajectory file

    # Define hinge regions as [(start1, end1), (start2, end2), ...]
    hinge_regions = [(102, 105), (234, 236), (263, 265)]

    best_frames, best_diff, max_score = find_highest_torsion_diff(pdb_ref, xtc_traj, hinge_regions)

    print(f"Best frame pair: {best_frames}")
    print(f"Maximum combined absolute torsion difference: {max_score}")

    # Plot the raw torsion difference for the best frame pair
    plot_torsion_difference(best_diff, best_frames, hinge_regions)
