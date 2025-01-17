def check_indices_in_line(line, delete_all_indices, delete_index_range_A, delete_index_range_B):
    """Check if any of the specified indices are in the given line."""
    parts = line.split()
    if len(parts) < 2:
        return False
    try:
        index1 = int(parts[0])
        index2 = int(parts[1])
    except ValueError:
        return False

    for start, end in delete_all_indices:
        if start <= index1 <= end or start <= index2 <= end:
            return True

    condition1 = any(start <= index1 <= end for start, end in delete_index_range_A) and \
                 any(start <= index2 <= end for start, end in delete_index_range_B)
    condition2 = any(start <= index1 <= end for start, end in delete_index_range_B) and \
                 any(start <= index2 <= end for start, end in delete_index_range_A)

    return condition1 or condition2

def process_file(file_path, start_marker, end_marker, delete_all_indices, delete_index_range_A, delete_index_range_B):
    """Process the file to find and print lines with specific indices between markers."""
    with open(file_path, 'r') as file:
        lines = file.readlines()

    start_index = None
    end_index = None
    count_matched = 0  # Initialize a counter for matched lines
    count_total = 0  # Initialize a counter for total lines between markers
    lines_to_delete = []  # List to store line indices to delete

    for i, line in enumerate(lines):
        if start_marker in line:
            start_index = i
        if end_marker in line:
            end_index = i
            break

    if start_index is None or end_index is None:
        print("Markers not found in the file.")
        return

    # Process lines between the markers
    for i in range(start_index + 1, end_index):
        line = lines[i].strip()
        count_total += 1  # Increment total line counter
        if check_indices_in_line(line, delete_all_indices, delete_index_range_A, delete_index_range_B):
            print(line)
            count_matched += 1  # Increment the counter for each matched line
            lines_to_delete.append(i)  # Add index to delete list

    # Print the total number of matched lines
    print(f"Deleted {count_matched} bonds out of a total of {count_total} elastic net bonds.")

    ### Save new modified itp file
    # Remove lines from the list based on indices in lines_to_delete
    lines_to_keep = [lines[i] for i in range(start_index + 1, end_index) if i not in lines_to_delete]
    # Write modified lines to a new file
    new_file_path = file_path.replace('.itp', '_modified_elastic_net.itp')
    with open(new_file_path, 'w') as new_file:
        new_file.writelines(lines[:start_index + 1])  # Write lines before start marker
        new_file.writelines(lines_to_keep)  # Write modified lines
        if end_index < len(lines):
            new_file.writelines(lines[end_index:])  # Write lines after end marker

    print(f"Modified file saved as: {new_file_path}")

if __name__ == "__main__":
    file_path = "1urp_AF-P02925-F1-model_v4.itp"
    start_marker = "; Rubber band"
    end_marker = "; Side chain bonds"
    delete_all_indices = [(219, 221), (496, 499), (557, 562)]
    delete_index_range_A = [(1, 218), (500, 556)]
    delete_index_range_B = [(222, 495), (563, 577)]


    process_file(file_path, start_marker, end_marker, delete_all_indices, delete_index_range_A, delete_index_range_B)