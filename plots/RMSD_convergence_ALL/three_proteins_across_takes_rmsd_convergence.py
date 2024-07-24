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

def centered_moving_average(data, window_size):
    half_window = window_size // 2
    padded_data = np.pad(data, (half_window, half_window-1), mode='edge')
    return np.convolve(padded_data, np.ones(window_size)/window_size, mode='valid')

def plot_dat_files(data, folder_names):
    colors = ['b', 'g', 'r', 'c', 'm']  # Colors for each group
    fig, axs = plt.subplots(len(folder_names), 1, figsize=(6, 5))
    for j, folder_name in enumerate(folder_names):
        means = []
        stds = []
        for i, (key, dataset_list) in enumerate(data[j].items()):
            for dataset in dataset_list:
                axs[j].plot(dataset, color=colors[i], alpha=0.3, label=f'{key}')  # Transparent curves
                avg_data = centered_moving_average(dataset, 50)
                axs[j].plot(avg_data, color=colors[i], linewidth=1)  # Running average with same color but solid

                mean_val = np.mean(avg_data)
                std_val = np.std(avg_data)
                means.append(mean_val)
                stds.append(std_val)

            mean_of_means = np.mean(means)
            mean_of_stds = np.mean(stds)
            print(f'Mean and STD for {key} in {folder_name} : Mean = {mean_of_means:.2f}, STD = {mean_of_stds:.2f}')

        axs[j].set_ylabel(folder_name)
        axs[-1].set_xlabel('Time (ns)')
        if j != len(folder_names) - 1:
            axs[j].set_xticklabels([])
        axs[j].set_ylim(0, 30)
        if j == 0:
            axs[j].set_yticks([0, 10, 20, 30])
        else:
            axs[j].set_yticks([0, 10, 20])

        axs[j].tick_params(axis='y', labelright=True, labelleft=False, right=True)
        axs[j].yaxis.grid(True, linestyle='-', alpha=0.3)
        axs[j].set_yticklabels([f'{tick} Å' for tick in axs[j].get_yticks()])



    legend_handles = [plt.Line2D([0], [0], color='red', label='FkpA'),
                      plt.Line2D([0], [0], color='green', label='SpeA'),
                      plt.Line2D([0], [0], color='blue', label='RbsB')]
    fig.legend(handles=legend_handles, loc='upper center', ncol=3)

    plt.subplots_adjust(hspace=0)
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    main_folder = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/plots/RMSD_convergence_ALL/'  # Specify the path to the overfolder
    folder_names = ['AMBER', 'CHARMM', 'SIRAH', 'M3', 'M2', 'M2 (PW)']  # Desired order of subplots
    data = []
    for folder_name in folder_names:
        folder_path = os.path.join(main_folder, folder_name)
        data.append(load_dat_files(folder_path))
    plot_dat_files(data, folder_names)