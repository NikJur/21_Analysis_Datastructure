import os
from tqdm import tqdm
from concurrent.futures import ProcessPoolExecutor

# Globals
root_directory = "./"

def process_file(file_path):
    # Replace this with your specific action
    print("Processing:", file_path, flush=True)

def traverse_directory_tree_parallel(root_path):
    file_list = []
    for root, dirs, files in os.walk(root_path):
        for file in files:
            file_path = os.path.join(root, file)
            if file_path.endswith(".tpr"):
                file_list.append(file_path)

    cpu_avail = os.cpu_count() or 1
    with ProcessPoolExecutor(max_workers=cpu_avail) as executor, tqdm(total=len(file_list), desc="Processing Files") as pbar:
        for file_path in file_list:
            executor.submit(process_file, file_path)
            pbar.update(1)

if __name__ == "__main__":
    traverse_directory_tree_parallel(root_directory)
    print("Processing complete.")