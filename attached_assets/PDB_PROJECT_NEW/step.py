import math


# Step 1: Read and parse the PDB file
def read_pdb_file(file_path):
    with open(file_path, 'r') as pdb_file:
        lines = pdb_file.readlines()
    return lines


def parse_pdb_lines(lines):
    data = {'serial': [], 'name': [], 'residue_name': [], 'chain_id': [], 'residue_number': [], 'x': [], 'y': [],
            'z': []}

    for line in lines:
        if line.startswith('ATOM'):
            data['serial'].append(int(line[6:11].strip()))
            data['name'].append(line[12:16].strip())
            data['residue_name'].append(line[17:20].strip())
            data['chain_id'].append(line[21].strip())
            data['residue_number'].append(int(line[22:26].strip()))
            data['x'].append(float(line[30:38].strip()))
            data['y'].append(float(line[38:46].strip()))
            data['z'].append(float(line[46:54].strip()))

    return data


def filter_data(data, column_name, search_value):
    filtered_data = {key: [] for key in data.keys()}
    for i, value in enumerate(data[column_name]):
        if value == search_value:
            for key in data.keys():
                filtered_data[key].append(data[key][i])
    return filtered_data


# Step 2: Calculate angles using the filtered data
def calculate_angles(data):
    angles = []
    for i in range(len(data['x']) - 2):
        vector1 = [data['x'][i + 1] - data['x'][i], data['y'][i + 1] - data['y'][i], data['z'][i + 1] - data['z'][i]]
        vector2 = [data['x'][i + 2] - data['x'][i + 1], data['y'][i + 2] - data['y'][i + 1],
                   data['z'][i + 2] - data['z'][i + 1]]

        dot_product = sum(v1 * v2 for v1, v2 in zip(vector1, vector2))
        magnitude1 = math.sqrt(sum(v1 ** 2 for v1 in vector1))
        magnitude2 = math.sqrt(sum(v2 ** 2 for v2 in vector2))

        angle_rad = math.acos(dot_product / (magnitude1 * magnitude2))
        angles.append(180.0 - math.degrees(angle_rad))  # Convert to degrees and invert

    return angles


# Step 3: Get the smallest 10 angles
def get_smallest_angles(data, top_n=10):
    sorted_angles = sorted(data['angles'])
    smallest_angles = sorted_angles[:top_n]

    print(f"Smallest {top_n} Angles:", smallest_angles)
    return smallest_angles


if __name__ == "__main__":
    # Step 1: Read, parse, and filter data
    pdb_file_path = "1a3n.pdb"  # Update with your PDB file path
    pdb_lines = read_pdb_file(pdb_file_path)
    parsed_data = parse_pdb_lines(pdb_lines)
    filtered_data = filter_data(parsed_data, "name", "CA")  # Filter for "CA" atoms

    # Step 2: Calculate angles and add them to the data
    angles = calculate_angles(filtered_data)
    filtered_data['angles'] = angles

    # Step 3: Print the smallest 10 angles
    smallest_angles = get_smallest_angles(filtered_data)
