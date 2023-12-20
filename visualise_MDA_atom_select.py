bb = u.select_atoms('backbone or name BB')
#######VISUALISATION
import matplotlib.pyplot as plt

# Extract coordinates of the backbone atoms
bb_positions = bb.positions
# Extract coordinates of SC1, SC2, and SC3 atoms
sc1 = u.select_atoms('name SC1')
sc1_positions = sc1.positions
sc2 = u.select_atoms('name SC2')
sc2_positions = sc2.positions
sc3 = u.select_atoms('name SC3')
sc3_positions = sc3.positions
# Create a 3D scatter plot
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')
# Plot the backbone atoms in red
ax.scatter(bb_positions[:, 0], bb_positions[:, 1], bb_positions[:, 2], c='r', marker='o', label='BB')
# Plot SC1, SC2, and SC3 atoms in green
ax.scatter(sc1_positions[:, 0], sc1_positions[:, 1], sc1_positions[:, 2], c='g', marker='o', label='SC1')
ax.scatter(sc2_positions[:, 0], sc2_positions[:, 1], sc2_positions[:, 2], c='g', marker='o', label='SC2')
ax.scatter(sc3_positions[:, 0], sc3_positions[:, 1], sc3_positions[:, 2], c='g', marker='o', label='SC3')
# Set axis labels (adjust as needed)
ax.set_xlabel('X Axis')
ax.set_ylabel('Y Axis')
ax.set_zlabel('Z Axis')
# Add a legend
ax.legend()
# Show the plot
plt.show()
##########################END###########