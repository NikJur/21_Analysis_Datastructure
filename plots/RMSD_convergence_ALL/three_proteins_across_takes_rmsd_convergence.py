import os
import matplotlib.pyplot as plt
import numpy as np

def load_dat_files(folder):
    dat_files = [file for file in os.listdir(folder) if file.endswith('.dat')]
    data = {}
    for file in dat_files:
        key = file.split('_')[0]  # Get the common part of the filename
        if key not in data:
            data[key] = []
        with open(os.path.join(folder, file), 'r') as f:
            lines = f.readlines()
            if folder.endswith(('M2', 'M2 (PW)')):
                # Every 2nd line
                data[key].append([float(line.strip()) for idx, line in enumerate(lines) if idx % 2 == 0])
            else:
                # Every 10th line
                data[key].append([float(line.strip()) for idx, line in enumerate(lines) if idx % 10 == 0])
    return data

def plot_dat_files(data, folder_names):
    colors = ['b', 'g', 'r', 'c', 'm']  # Colors for each group
    fig, axs = plt.subplots(len(folder_names), 1, figsize=(6, 5))
    for j, folder_name in enumerate(folder_names):
        for i, (key, dataset_list) in enumerate(data[j].items()):
            for dataset in dataset_list:
                axs[j].plot(dataset, color=colors[i], label=f'{key}')
        axs[j].set_ylabel(folder_name)
        axs[-1].set_xlabel('Time (ns)')
        # Remove x-axis ticks for all subplots except the last one
        if j != len(folder_names) - 1:
            axs[j].set_xticklabels([])
        axs[j].set_ylim(0, 30)  # Set y-axis limits
        if j ==0:
            axs[j].set_yticks([0, 10, 20, 30])
        else:
            axs[j].set_yticks([0, 10, 20])

        # Move y-axis labels to the right side
        axs[j].tick_params(axis='y', labelright=True, labelleft=False, right=True)
        # Add grid
        axs[j].yaxis.grid(True, linestyle='-', alpha=0.3)
        # Add Angstrom symbol (Å) to y-axis tick labels
        axs[j].set_yticklabels([f'{tick} Å' for tick in axs[j].get_yticks()])

    # Create legend with only three labels
    legend_handles = [plt.Line2D([0], [0], color='red', label='FkpA'),
                      plt.Line2D([0], [0], color='green', label='SpeA'),
                      plt.Line2D([0], [0], color='blue', label='RbsB')]
    fig.legend(handles=legend_handles, loc='upper center', ncol=3)

    # Adjust spacing between subplots
    plt.subplots_adjust(hspace=0)  # Change the value as needed

    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    main_folder = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/plots/RMSD_convergence_all'  # Specify the path to the overfolder
    folder_names = ['AMBER', 'CHARMM', 'SIRAH', 'M3', 'M2', 'M2 (PW)']  # Desired order of subplots
    data = []
    for folder_name in folder_names:
        folder_path = os.path.join(main_folder, folder_name)
        data.append(load_dat_files(folder_path))
    plot_dat_files(data, folder_names)