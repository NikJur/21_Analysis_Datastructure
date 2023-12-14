import os
from concurrent.futures import ProcessPoolExecutor
from tqdm import tqdm
import Checksum
import multiprocessing
import Rid_the_water

# Lock for file writing
file_write_lock = multiprocessing.Lock()

def process_file(file_path):
    try:
        print("Processing:", file_path)
        Rid_the_water.remove_solvent_from_xtc(file_path)
        checksum = Checksum.compute_checksum_CRC32(file_path)
        with file_write_lock:
            Checksum.store_checksum(file_path, checksum)
        print("Processed:", file_path)
    except Exception as e:
        print(f"Error processing file {file_path}: {e}")

def traverse_directory_tree_parallel(root_path, remove_solvent=False):
    file_list = []
    for root, dirs, files in os.walk(root_path):
        for file in files:
            file_path = os.path.join(root, file)
            if file_path.endswith(".xtc") and "_noWater.xtc" not in file_path:
                file_list.append(file_path)

    cpu_avail = (os.cpu_count() or 1)
    print(f"Maximum available cpu used: {cpu_avail}")

    existing_checksums = Checksum.load_checksums()
    if remove_solvent:
        with ProcessPoolExecutor(max_workers=cpu_avail) as executor, tqdm(total=len(file_list), desc="Processing Files", colour='yellow') as pbar:
            futures = []
            for file_path in file_list:
                if file_path not in existing_checksums or existing_checksums[file_path] != Checksum.compute_checksum_CRC32(file_path):
                    # Process the file only if it hasn't been processed or has changed
                    future = executor.submit(process_file, file_path)
                    future.add_done_callback(lambda p: pbar.update(1))
                    futures.append(future)
            for future in futures:
                future.result()
    print("Processing complete.")

# Example usage
if __name__ == "__main__":
    traverse_directory_tree_parallel("./", remove_solvent=True)