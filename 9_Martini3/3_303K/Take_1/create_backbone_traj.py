import MDAnalysis as mda
from MDAnalysis.coordinates import DCD

# Load your topology and trajectory files
u = mda.Universe("md_0_1Mu.pdb", "md_noWater_PBC_unwrapped_1000FRAMES.xtc")

# Select only the backbone atoms
backbone = u.select_atoms("protein and (backbone or name BB)")

# Create a writer for the new trajectory file
with mda.Writer("md_1000_backbone.xtc", backbone.n_atoms) as W:
    for ts in u.trajectory:
        W.write(backbone)
