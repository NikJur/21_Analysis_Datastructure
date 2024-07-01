import os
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


def calculate_iou(curves):
    intersection_area = np.sum(np.min(curves, axis=0))
    union_area = np.sum(np.max(curves, axis=0))
    return intersection_area / union_area


def main():
    main_folder = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/plots/RMSD_convergence_ALL'  # Specify the path to the overfolder
    folder_names = ['AMBER', 'CHARMM', 'SIRAH', 'M3', 'M2', 'M2 (PW)']  # Desired order of subplots
    data = []
    for folder_name in folder_names:
        folder_path = os.path.join(main_folder, folder_name)
        data.append(load_dat_files(folder_path))

    for j, folder_name in enumerate(folder_names):
        print(f"Folder: {folder_name}")
        for key, dataset_list in data[j].items():
            # Stack datasets to create a 2D array (each row is a dataset)
            curves = np.array(dataset_list)
            # Calculate IoU for the current group of curves
            iou = calculate_iou(curves)
            print(f"{key}: IoU = {iou:.4f}")


if __name__ == "__main__":
    main()