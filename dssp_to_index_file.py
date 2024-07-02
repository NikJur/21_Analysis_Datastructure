def find_structure_ranges(dssp_sequence, symbols):
    ranges = []
    start = None

    for i, symbol in enumerate(dssp_sequence):
        if symbol in symbols:
            if start is None:
                start = i + 1
        else:
            if start is not None:
                ranges.append((start, i))
                start = None

    if start is not None:
        ranges.append((start, len(dssp_sequence)))

    return ranges

def format_ranges(ranges):
    formatted_ranges = []
    for start, end in ranges:
        if start == end:
            formatted_ranges.append(f'resid {start}')
        else:
            formatted_ranges.append(f'resid {start}:{end}')
    return ' or '.join(formatted_ranges)

def dssp_to_index(filename):
    # Open the file and read the first row
    with open(filename, 'r') as file:
        first_row = file.readline().strip()

    # Define symbols for different structures
    alpha_helix_symbols = {'H', 'G', 'I', 'P'}
    beta_sheet_symbols = {'B', 'E'}
    other_structure_symbols = {'S', 'T', '=', '~'}

    # Find the ranges for each structure
    alpha_helix_ranges = find_structure_ranges(first_row, alpha_helix_symbols)
    beta_sheet_ranges = find_structure_ranges(first_row, beta_sheet_symbols)
    other_structure_ranges = find_structure_ranges(first_row, other_structure_symbols)

    # Format the ranges
    alpha_helix_str = format_ranges(alpha_helix_ranges)
    beta_sheet_str = format_ranges(beta_sheet_ranges)
    other_structure_str = format_ranges(other_structure_ranges)

    return (alpha_helix_str,beta_sheet_str,other_structure_str)

if __name__ == "__main__":
    filename = '/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/Take_1/DSSP_results/SpeA_dssp.dat'
    alpha_helix_str, beta_sheet_str, other_structure_str = dssp_to_index(filename)

    # Output the ranges as single long strings
    print("Alpha helices:")
    print(alpha_helix_str)

    print("\nBeta sheets:")
    print(beta_sheet_str)

    print("\nOther structures:")
    print(other_structure_str)