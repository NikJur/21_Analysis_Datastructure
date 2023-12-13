import hashlib #MD-5 checksum
import os
import zlib # CRC-32 checksum (faster, less secure)

# Define the file to store checksums
checksums_file = "checksums_CRC32.txt"

def compute_checksum_MD5(file_path):
    # Compute checksum for a file
    hasher = hashlib.md5()
    with open(file_path, 'rb') as f:
        for chunk in iter(lambda: f.read(4096), b''):
            hasher.update(chunk)
    return hasher.hexdigest()

def compute_checksum_CRC32(file_path):
    # Compute CRC-32 checksum for a file
    checksum = 0
    with open(file_path, 'rb') as f:
        for chunk in iter(lambda: f.read(4096), b''):
            checksum = zlib.crc32(chunk, checksum) & 0xFFFFFFFF
    return format(checksum, '08x')  # Convert the checksum to a hexadecimal string

def store_checksum(file_path, checksum):
    # Store checksum in a file
    with open(checksums_file, 'a') as f:
        f.write(f"{file_path}:{checksum}\n")

def load_checksums():
    # Load existing checksums from file
    checksums = {}
    if os.path.exists(checksums_file):
        with open(checksums_file, 'r') as f:
            lines = f.readlines()
            for line in lines:
                parts = line.strip().split(':')
                if len(parts) == 2:
                    file_path, checksum = parts
                    checksums[file_path] = checksum
    return checksums

# Example usage:
load_checksums()
path = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/10_Martini2_nonPW/2_identical/1nnx/Take_5/md_0_1Mu.xtc"
checksum = compute_checksum_CRC32(path)
store_checksum(path, checksum)