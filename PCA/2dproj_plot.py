import matplotlib.pyplot as plt
import os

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


if __name__ == "__main__":
    plot_2dproj('/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/SIRAH/FkpA_proj.xvg', save_fig=False, save_name=None, save_dir=None)

    base_dir = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/PCA/"
    filenames = ['RbsB_proj.xvg', 'SpeA_proj.xvg', 'FkpA_proj.xvg']
    # save_plot_for_each_forcefield_and_folder(base_dir, filenames)