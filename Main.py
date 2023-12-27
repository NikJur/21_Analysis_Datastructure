import os
from concurrent.futures import ProcessPoolExecutor
from tqdm import tqdm
import Checksum
import multiprocessing
import Rid_the_water
import Gromacs_gmx_bash_imports
import RMSD_calculator

# Lock for file writing
file_write_lock = multiprocessing.Lock()

def process_water(file_path):
    try:
        print("Processing:", file_path)
#        Rid_the_water.remove_solvent_from_xtc(file_path)
        checksum = Checksum.compute_checksum_CRC32(file_path)
        with file_write_lock:
            Checksum.store_checksum(file_path, checksum, "process_water")
        print("Processed:", file_path)
    except Exception as e:
        print(f"Error processing file {file_path}: {e}")

def whole_traj(xtc_noWater):
    try:
        print("Processing:", xtc_noWater)
        Gromacs_gmx_bash_imports.PBC_unwrap(xtc_noWater)
        checksum = Checksum.compute_checksum_CRC32(xtc_noWater)
        with file_write_lock:
            Checksum.store_checksum(xtc_noWater, checksum, "whole_traj")
        print("Processed:", xtc_noWater)
    except Exception as e:
        print(f"Error processing file {xtc_noWater}: {e}")

def process_RMSD(xtc_PBCunwrapped):
        print("Processing:", xtc_PBCunwrapped)
        RMSD_calculator.calculate_RMSD(xtc_PBCunwrapped)
        checksum = Checksum.compute_checksum_CRC32(xtc_PBCunwrapped)
        with file_write_lock:
            Checksum.store_checksum(xtc_PBCunwrapped, checksum, "process_RMSD")
        print("Processed:", xtc_PBCunwrapped)


def traverse_directory_tree_parallel(root_path, remove_solvent=False, calculate_RMSD=False):
    cpu_avail = (os.cpu_count() or 1)
    print(f"Maximum available cpu used: {cpu_avail}")

    ## Removing Solvent to _noWater.xtc
#    existing_checksums = Checksum.load_checksums()
    if remove_solvent:
        file_list = []
        for root, dirs, files in os.walk(root_path):
            for file in files:
                file_path = os.path.join(root, file)
                if file_path.endswith(".xtc") and ("_noWater.xtc" not in file_path) and ("_PBCunwrapped.xtc" not in file_path):
                    file_list.append(file_path)
        with (ProcessPoolExecutor(max_workers=cpu_avail) as executor, tqdm(total=len(file_list), desc="Remove Solvent", colour='yellow') as pbar):
            futures = []
            for file_path in file_list:
                print(Checksum.checksum_exists("key_1", Checksum.compute_checksum_CRC32(file_path)))
                if not Checksum.checksum_exists("key_1", Checksum.compute_checksum_CRC32(file_path)):
                    # Process the file only if it hasn't been processed or has changed
                    future = executor.submit(process_water, file_path)
                    future.add_done_callback(lambda p: pbar.update(1))
                    futures.append(future)
            for future in futures:
                future.result()
        print("Solvent removing complete.")

    # make trajectory whole and generate pdb from tpr with Gromacs
    if calculate_RMSD: #or RMSF or...
        existing_checksums = Checksum.load_checksums()
        noWater_list = []
        for root, dirs, files in os.walk(root_path):
            for file in files:
                file_path = os.path.join(root, file)
                if file_path.endswith("_noWater.xtc"):
                    noWater_list.append(file_path)
        with ProcessPoolExecutor(max_workers=cpu_avail) as executor, tqdm(total=len(noWater_list), desc="Making trajectory whole", colour='yellow') as pbar:
            futures = []
            for file_path in noWater_list:
                if file_path not in existing_checksums or existing_checksums[file_path] != Checksum.compute_checksum_CRC32(file_path):
                    # Process the file only if it hasn't been processed or has changed
                    future = executor.submit(whole_traj, file_path)
                    future.add_done_callback(lambda p: pbar.update(1))
                    futures.append(future)
            for future in futures:
                future.result()
        print("Make trajectories whole complete.")

    ## Calculate RMSD
    if calculate_RMSD:
        existing_checksums = Checksum.load_checksums()
        PBCunwrapped_list = []
        for root, dirs, files in os.walk(root_path):
            for file in files:
                file_path = os.path.join(root, file)
                if file_path.endswith("_noWater_PBCunwrapped.xtc"):
                    PBCunwrapped_list.append(os.path.abspath(file_path))
        with ProcessPoolExecutor(max_workers=cpu_avail) as executor, tqdm(total=len(PBCunwrapped_list), desc="Calculating RMSD", colour='yellow') as pbar:
            futures = []
            for file_path in PBCunwrapped_list:
                if file_path not in existing_checksums or existing_checksums[file_path] != Checksum.compute_checksum_CRC32(file_path):
                    # Process the file only if it hasn't been processed or has changed
                    future = executor.submit(process_RMSD, file_path)
                    future.add_done_callback(lambda p: pbar.update(1))
                    futures.append(future)
            for future in futures:
                future.result()
        print("Computing RMSD complete.")


# Example usage
if __name__ == "__main__":
    traverse_directory_tree_parallel("./", remove_solvent=True, calculate_RMSD=False)