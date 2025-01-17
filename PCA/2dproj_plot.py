import matplotlib.pyplot as plt
from sklearn.cluster import KMeans
import os
import numpy as np

def plot_2dproj(file_path, save_fig=True, save_name=None, save_dir=None):
    # Read the data from the file
    data = []
    with open(file_path) as f:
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

    if save_fig:
        if save_name is None:
            save_name = "2dProjection.png"
        if save_dir is not None:
            save_path = os.path.join(save_dir, save_name)
        else:
            save_path = save_name
        plt.savefig(save_path)
        plt.close()

    else:
        # Show the plot
        plt.show()
    return None

def plot_2dproj_combined2(file_path, save_fig=True, save_name=None, save_dir=None):
    # Read the data from the file
    data = []
    with open(file_path) as f:
        for line in f:
            if line.startswith(('#', '@')) or not line.strip():
                continue  # Skip comment lines and empty lines
            # Convert line to a list of floats and check if there are exactly 2 values
            values = list(map(float, line.split()))
            if len(values) == 2:
                data.append(tuple(values))  # Only add valid (x, y) points

    # Ensure there is enough data for all replicas
    total_points = len(data)
    points_per_replica = 1000
    num_replicas = 10
    expected_points = points_per_replica * num_replicas

    if total_points < expected_points:
        raise ValueError(f"Not enough data points: expected {expected_points}, but got {total_points}.")

    # Create color gradients for the replicas
    red_shades = plt.cm.Reds(np.linspace(0.4, 1, 5))  # 5 shades of red
    blue_shades = plt.cm.Blues(np.linspace(0.4, 1, 5))  # 5 shades of blue
    colors = np.concatenate([red_shades, blue_shades])

    # Plot the data
    plt.figure(figsize=(6, 5))
    for i in range(num_replicas):
        start_index = i * points_per_replica
        end_index = start_index + points_per_replica
        replica_data = data[start_index:end_index]

        # Ensure we have data to plot
        if len(replica_data) < points_per_replica:
            raise ValueError(f"Replica {i + 1} has less than {points_per_replica} points.")

        x, y = zip(*replica_data)
        plt.scatter(x, y, color=colors[i], label=f'Replica {i + 1}', alpha=0.6, s=10)

    # Add labels and title
    plt.xlabel("Projection on eigenvector 1 (nm)")
    plt.ylabel("Projection on eigenvector 2 (nm)")
    # plt.title("2D projection of trajectory")
    # plt.legend()
    plt.grid(True)

    # Create the custom legend for AMBER (red) and CHARMM (blue)
    amber_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='red', markersize=10, label="M3")
    charmm_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='blue', markersize=10, label="M3 (edited network)")
    plt.legend(handles=[amber_patch, charmm_patch], loc='upper right')

    if save_fig:
        if save_name is None:
            save_name = "2dProjection.png"
        if save_dir is not None:
            save_path = os.path.join(save_dir, save_name)
        else:
            save_path = save_name
        plt.savefig(save_path)
        plt.close()

    else:
        # Show the plot
        plt.show()

    return None


def plot_2dproj_combined3(file_path, save_fig=True, save_name=None, save_dir=None):
    # Read the data from the file and store line numbers
    data = []
    with open(file_path) as f:
        for line in f:
            if line.startswith(('#', '@')) or not line.strip():
                continue  # Skip comment lines and empty lines
            # Convert line to a list of floats and check if there are exactly 2 values
            values = list(map(float, line.split()))
            if len(values) == 2:
                data.append(tuple(values))  # Only add valid (x, y) points

    # Ensure there is enough data for all replicas
    data = np.array(data)
    total_points = len(data)
    points_per_replica = 1000
    num_replicas = 15
    expected_points = points_per_replica * num_replicas

    if total_points < expected_points:
        raise ValueError(f"Not enough data points: expected {expected_points}, but got {total_points}.")

    # Create color gradients for the replicas
    red_shades = plt.cm.Blues(np.linspace(0.4, 1, 5))   # 5 shades of blue for AMBER
    blue_shades = plt.cm.Wistia(np.linspace(0.4, 1, 5))  # 5 shades of yellow for CHARMM
    yellow_shades = plt.cm.Greens(np.linspace(0.4, 1, 5))  # 5 shades of green for SIRAH
    colors = np.concatenate([red_shades, blue_shades, yellow_shades])

    # Plot the data with assigned colors
    fig, ax = plt.subplots(figsize=(6, 5))
    for i in range(num_replicas):
        start_index = i * points_per_replica
        end_index = start_index + points_per_replica
        replica_data = data[start_index:end_index]

        # Assign color to the current replica based on its index
        ax.scatter(replica_data[:, 0], replica_data[:, 1], color=colors[i], alpha=0.6, s=1)

    # Add labels and title
    plt.xlabel("Projection on eigenvector 1 (nm)")
    plt.ylabel("Projection on eigenvector 2 (nm)")
    plt.grid(True)

    # Create the custom legend for AMBER (blue), CHARMM (yellow), and SIRAH (green)
    amber_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='blue', markersize=10, label="AMBER")
    charmm_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='yellow', markersize=10, label="CHARMM")
    sirah_patch = plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='green', markersize=10, label="SIRAH")
    plt.legend(handles=[amber_patch, charmm_patch, sirah_patch], loc='upper right')

    # Function to handle clicks
    def onpick(event):
        if event.xdata is None or event.ydata is None:
            return  # Ignore clicks outside the plot area

        # Get the mouse click coordinates
        mouse_x, mouse_y = event.xdata, event.ydata

        # Calculate the distance between the click and all points
        distances = np.sqrt((data[:, 0] - mouse_x)**2 + (data[:, 1] - mouse_y)**2)
        closest_index = np.argmin(distances)

        # Print the corresponding line number from the file (1-based index)
        print(f"Point clicked: {data[closest_index]}. Corresponding to line {closest_index + 1} in the file.")

    # Connect the pick event to the plot
    fig.canvas.mpl_connect('button_press_event', onpick)

    if save_fig:
        if save_name is None:
            save_name = "2dProjection.png"
        if save_dir is not None:
            save_path = os.path.join(save_dir, save_name)
        else:
            save_path = save_name
        plt.savefig(save_path)
        plt.close()

    else:
        # Show the plot
        plt.show()

    return None



def save_plot_for_each_forcefield_and_folder(base_dir, filenames):
    """Saves the cumulative variance covered by the first two eigenvectors for each file plot in PCA for each force field and protein."""
    # Iterate through each folder and process the files
    for folder_name in os.listdir(base_dir):
        folder_path = os.path.join(base_dir, folder_name)
        if os.path.isdir(folder_path):
            print(f'Folder: {folder_name} in progress')
            for filename in filenames:
                filepath = os.path.join(folder_path, filename)
                if os.path.isfile(filepath):
                    save_name = f"{folder_name}_{filename}.png"
                    plot_2dproj(filepath, save_fig=True, save_name=save_name, save_dir=base_dir)
                else:
                    print(f'  {filename}: File not found')
    return None




def load_and_combine_data(file_path, points_per_replica=1000, num_replicas=15):
    """Load data from file and combine all replicas into a single dataset."""
    data = []
    with open(file_path) as f:
        for line in f:
            if line.startswith(('#', '@')):
                continue  # Skip comment lines
            data.append(list(map(float, line.split())))

    # Convert the data to a numpy array for easier manipulation
    data = np.array(data)

    # Combine all replicas
    combined_data = []
    for i in range(num_replicas):
        start_index = i * points_per_replica
        end_index = start_index + points_per_replica
        replica_data = data[start_index:end_index]
        combined_data.append(replica_data)

    combined_data = np.vstack(combined_data)  # Stack all replicas vertically

    return combined_data


def elbow_method(data, max_k=10):
    """Apply the Elbow method to determine the optimal number of clusters."""
    wcss = []
    for k in range(1, max_k + 1):
        kmeans = KMeans(n_clusters=k, init='k-means++', max_iter=300, n_init=10, random_state=42)
        kmeans.fit(data)
        wcss.append(kmeans.inertia_)  # Inertia is the WCSS

    # Plot the Elbow method result
    plt.figure(figsize=(5, 4))
    plt.plot(range(1, max_k + 1), wcss, marker='o', linestyle='--')
    plt.title('Elbow Method')
    plt.xlabel('Number of clusters')
    plt.ylabel('WCSS')
    plt.grid(True)
    plt.show()

    return wcss

def plot_kmeans_clusters(data, k):
    """Apply K-means clustering with specified K and plot the data colored by clusters."""
    # Apply K-means clustering
    kmeans = KMeans(n_clusters=k, init='k-means++', max_iter=300, n_init=10, random_state=42)
    clusters = kmeans.fit_predict(data)

    # Plot the clustered data
    plt.figure(figsize=(5, 4))
    plt.scatter(data[:, 0], data[:, 1], c=clusters, cmap='viridis', alpha=0.6, s=10)
    plt.xlabel("Projection on eigenvector 1 (nm)")
    plt.ylabel("Projection on eigenvector 2 (nm)")
    plt.title(f"K-means Clustering (K={k})")
    plt.grid(True)
    plt.show()


if __name__ == "__main__":
    file_path = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/AMBER_CHARMM_comp/AMBERCHARMMSIRAH_RbsB_proj.xvg'
    file_path3 = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/AMBER_CHARMM_comp/AMBERCHARMMSIRAH_FkpA_proj.xvg'
    file_path2 = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/M3_M3edited_comp/RbsB_proj.xvg'
    # plot_2dproj(file_path, save_fig=False, save_name=None, save_dir=None)
    # plot_2dproj_combined2(file_path2, save_fig=False, save_name=None, save_dir=None)       # PCA M3 & M3_edited on same plot
    # plot_2dproj_combined3(file_path3, save_fig=False, save_name=None, save_dir=None)         # PCA AMBER & CHARMM & SIRAH on same plot

    # Example to save plot for each forcefield and folder
    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/"
    filenames = ['RbsB_proj.xvg', 'SpeA_proj.xvg', 'FkpA_proj.xvg']
    # save_plot_for_each_forcefield_and_folder(base_dir, filenames)

    # Apply the Elbow method to determine the optimal number of clusters
    combined_data = load_and_combine_data(file_path)
    # elbow_method(combined_data)
    # Plot the data using K-means with a specified number of clusters (e.g., K=3)
    k = 4  # You can set this to the desired number of clusters
    plot_kmeans_clusters(combined_data, k)
