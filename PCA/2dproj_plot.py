import matplotlib.pyplot as plt

# Read the data from the file
data = []
with open('/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/AMBER/SpeA_proj.xvg') as f:
    for line in f:
        if line.startswith(('#', '@')):
            continue  # Skip comment lines
        data.append(list(map(float, line.split())))

# Convert the data to a list of tuples
data = [tuple(point) for point in data]

# Define the number of points per replica and the number of replicas
points_per_replica = 1000
num_replicas = 5

# Colors for each replica
colors = ['red', 'green', 'blue', 'purple', 'orange']

# Plot the data
plt.figure(figsize=(5, 4))
for i in range(num_replicas):
    start_index = i * points_per_replica
    end_index = start_index + points_per_replica
    replica_data = data[start_index:end_index]
    x, y = zip(*replica_data)
    plt.scatter(x, y, color=colors[i], label=f'Replica {i+1}', alpha=0.6, s=10)

# Add labels and title
plt.xlabel("Projection on eigenvector 1 (nm)")
plt.ylabel("Projection on eigenvector 2 (nm)")
# plt.title("2D projection of trajectory")
# plt.legend()
plt.grid(True)

# Show the plot
plt.show()