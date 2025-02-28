import MDAnalysis as mda
from MDAnalysis.analysis.rms import RMSD
import mdtraj as md
import numpy as np


def radgyr(atomgroup):
    """Calculate the radius of gyration for a given AtomGroup."""
    masses = atomgroup.masses
    total_mass = np.sum(masses)

    coordinates = atomgroup.positions
    center_of_mass = atomgroup.center_of_mass()

    ri_sq = (coordinates - center_of_mass) ** 2
    sq = np.sum(ri_sq, axis=1)
    sq_rs = np.array([sq, np.sum(ri_sq[:, [1, 2]], axis=1),
                      np.sum(ri_sq[:, [0, 2]], axis=1),
                      np.sum(ri_sq[:, [0, 1]], axis=1)])

    rog_sq = np.sum(masses * sq_rs, axis=1) / total_mass
    return np.sqrt(rog_sq)[0]  # Return the total RoG


def calculate_radius_of_gyration(pdb_file):
    """Compute the radius of gyration for the backbone of a PDB structure."""
    u = mda.Universe(pdb_file)
    backbone = u.select_atoms("backbone")
    return radgyr(backbone)


def calculate_rmsd(pdb_file, reference_file):
    """Compute RMSD of the backbone relative to a reference structure."""
    ref = mda.Universe(reference_file)
    mob = mda.Universe(pdb_file)

    # Select only the backbone atoms
    ref_backbone = ref.select_atoms("backbone")
    mob_backbone = mob.select_atoms("backbone")

    # Exclude the last atom in the mobile structure
    mob_backbone = mob_backbone[:-1]

    # Ensure the selections have the same number of atoms
    if len(ref_backbone) != len(mob_backbone):
        raise ValueError(f"Mismatch in number of atoms: Reference has {len(ref_backbone)}, but mobile has {len(mob_backbone)}.")

    rmsd_calc = RMSD(mob_backbone, ref_backbone).run()
    return rmsd_calc.rmsd[-1, 2]  # Last frame RMSD


def calculate_sasa(pdb_file):
    """Compute the solvent-accessible surface area (SASA) using MDTraj."""
    traj = md.load(pdb_file)  # Load PDB structure
    sasa = md.shrake_rupley(traj, mode="residue", probe_radius=0.191)  # Compute per-residue SASA
    total_sasa = sasa.sum(axis=1)  # Sum over all residues for total SASA
    return total_sasa.mean()  # Return average SASA over frames


def main():
    pdb_files = ["1ba2_molA.pdb", "1ba2_molB.pdb", "2dri.pdb", "1urp.pdb"]
    reference_file = "RbsB_backbone_reference.pdb"

    results = {}

    for pdb in pdb_files:
        try:
            rog = calculate_radius_of_gyration(pdb)
            rmsd = calculate_rmsd(pdb, reference_file)
            sasa = calculate_sasa(pdb)  # New SASA calculation
            results[pdb] = {"Radius of Gyration (Å)": rog,
                            "RMSD (Å)": rmsd,
                            "SASA (nm²)": sasa}  # Store SASA
        except Exception as e:
            print(f"Error processing {pdb}: {e}")

    for pdb, values in results.items():
        print(f"{pdb}: RoG = {values['Radius of Gyration (Å)']:.3f} Å, "
              f"RMSD = {values['RMSD (Å)']:.3f} Å, "
              f"SASA = {values['SASA (nm²)']:.3f} nm²")

if __name__ == "__main__":
    main()
