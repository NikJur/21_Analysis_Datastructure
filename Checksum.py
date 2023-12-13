import hashlib #MD-5 checksum
import os
import zlib # CRC-32 checksum (faster, less secure)

# Globals
# Define the file to store checksums
CHECKSUMS_FILE = "checksums_CRC32.txt"

def compute_checksum_MD5_full(file_path):
    # Compute checksum for a file
    hasher = hashlib.md5()
    with open(file_path, 'rb') as f:
        for chunk in iter(lambda: f.read(8192), b''):
            hasher.update(chunk)
    return hasher.hexdigest()

def compute_checksum_CRC32(file_path, last_bytes_to_include = 21734636):
    # Compute CRC-32 checksum for the last specified bytes in a file
    checksum = 0
    with open(file_path, 'rb') as f:
        # Move the file pointer to the beginning of the last specified bytes
        f.seek(-last_bytes_to_include, os.SEEK_END)
        # Read and update checksum for the specified range
        while True:
            chunk = f.read(min(4096, last_bytes_to_include))
            if not chunk:
                break
            checksum = zlib.crc32(chunk, checksum) & 0xFFFFFFFF
    return format(checksum, '08x')  # Convert the checksum to a hexadecimal string

    # # Compute CRC-32 checksum for a file
    # checksum = 0
    # with open(file_path, 'rb') as f:
    #     for chunk in iter(lambda: f.read(4096), b''):
    #         checksum = zlib.crc32(chunk, checksum) & 0xFFFFFFFF
    # return format(checksum, '08x')  # Convert the checksum to a hexadecimal string



def store_checksum(file_path, checksum):
    # Store checksum in a file
    with open(CHECKSUMS_FILE, 'a') as f:
        f.write(f"{file_path}:{checksum}\n")

def load_checksums():
    # Load existing checksums from file
    checksums = {}
    if os.path.exists(CHECKSUMS_FILE):
        with open(CHECKSUMS_FILE, 'r') as f:
            lines = f.readlines()
            for line in lines:
                parts = line.strip().split(':')
                if len(parts) == 2:
                    file_path, checksum = parts
                    checksums[file_path] = checksum
    return checksums

# Example usage:
if __name__ == "__main__":
    load_checksums()
    path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5/md_0_1Mu.xtc"
    checksum = compute_checksum_CRC32(path)
    store_checksum(path, checksum)