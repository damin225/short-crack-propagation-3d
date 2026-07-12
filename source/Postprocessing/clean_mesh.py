import numpy as np
import trimesh

# Direct read crack from geof file
def read_geof(filename):
	# Open the input file for reading
	with open(filename, "r") as file:
	    # Initialize empty lists to store data
	    node_data = []
	    element_data = []
	    nset_data = []
	    faset_data = []
	    lip_data = []

	    # Set initial values for flags
	    read_nodes = False
	    read_elements = False
	    read_nset = False
	    read_faset = False
	    read_lip = False

	    # Read each line of the file
	    for line in file:
	        # Strip any leading or trailing whitespace
	        line = line.strip()

	        # Check for start of node data
	        if line == "**node":
	            read_nodes = True
	            # Skip the next line (which defines the number of nodes and dimension of nodes)
	            next(file)
	            continue

	        # Check for end of node data
	        if line.startswith("**"):
	            read_nodes = False

	        # Check for start of element data
	        if line == "**element":
	            read_elements = True
	            # Skip the next line (which defines the number of nodes and dimension of nodes)
	            next(file)
	            continue

	        # Check for end of element data
	        if line.startswith("**"):
	            read_elements = False

	        # Check for start of nset data
	        if line.startswith("**nset FRONT"):
	            read_nset = True
	            continue

	        # Check for end of nset data
	        if line.startswith("**"):
	            read_nset = False

	        # Check for start of nset data
	        if line.startswith("**nset lip"):
	            read_lip = True
	            continue

	        # Check for end of lip data
	        if line.startswith("**"):
	            read_lip = False

	        # Check for start of faset data
	        if line.startswith("**faset SIDE0"):
	            read_faset = True
	            continue

	        # Check for end of faset data
	        if line.startswith("**"):
	            read_faset = False

	        # Read nodal data if flag is set
	        if read_nodes and line:
	            node_id, x, y, z = line.split()
	            node_data.append([int(node_id), float(x), float(y), float(z)])

	        # Read element data if flag is set
	        if read_elements and line:
	            element_id, element_type, *node_ids = line.split()
	            element_data.append([int(element_id), element_type, *map(int, node_ids)])

	        # Read nset data if flag is set
	        if read_nset and line:
	            nset_data.extend(map(int, line.split()))

	        # Read faset data if flag is set
	        if read_faset and line:
	            faset_data.append(line.split()[1:])

	        if read_lip and line:
	        	lip_data.extend(map(int, line.split()))

	# Convert data to NumPy arrays
	node_data = np.array(node_data)
	element_data = np.array(element_data)
	nset_data = np.array(nset_data)
	faset_data = np.array(faset_data).astype(int)
	lip_data = np.array(lip_data)

	element_data = np.delete(element_data, 1, 1).astype(int)

	# Renumber nodes if necessary
	old_node_ids = node_data[:, 0]
	new_node_ids = np.arange(1, len(node_data) + 1)
	if not np.array_equal(old_node_ids, new_node_ids):
	    print('Node numbering is not continuous, renumbering nodes...')
	    # Create a dictionary to map old node IDs to new node IDs
	    id_map = dict(zip(old_node_ids, new_node_ids))

	    # Replace old node IDs with new node IDs in nodal data
	    node_data[:, 0] = new_node_ids

	    # Replace old node IDs with new node IDs in nset data
	    for i, old_id in enumerate(nset_data):
	        if old_id in id_map:
	            nset_data[i] = id_map[old_id]


	    for i, old_id in enumerate(lip_data):
	        if old_id in id_map:
	            lip_data[i] = id_map[old_id]

	    # Replace old node IDs with new node IDs in faset data
	    for i, face in enumerate(faset_data):
	        for j, old_id in enumerate(face):
	            if old_id in id_map:
	                faset_data[i][j] = id_map[old_id]

	    # Replace old node IDs with new node IDs in element data
	    for i, element in enumerate(element_data):
	        for j, old_id in enumerate(element[1:]):
	            if old_id in id_map:
	                element_data[i][j+1] = id_map[old_id]

	# Renumber the nodes in faset wrt the front node
	for i in range(faset_data.shape[0]):
		curr_line = faset_data[i, :]
		indices = np.where(np.isin(lip_data, curr_line))[0]
		faset_data[i,:] = indices

	return node_data, element_data


def reorder_ccw(node_data, element_data):
	for element in element_data:
		coords = node_data[element[1:]-1, 1:]
		idx = arrange_triangle_ccw(coords[0], coords[1], coords[2])
		element[1:] = element[1:][idx]
	return element_data


def arrange_triangle_ccw(p1, p2, p3):
    """
    Given the three points of a triangular element in 3D space, arranges the points in counter-clockwise (CCW) order
    Returns the indices of the arranged points as a numpy array of shape (3,)
    """
    # Calculate the normal vector of the triangle using the cross product
    v1 = p2 - p1
    v2 = p3 - p1
    normal = np.cross(v1, v2)
    
    # Calculate the centroid of the triangle
    centroid = (p1 + p2 + p3) / 3
    
    # Sort the points based on their angle with the centroid and the normal vector
    points = np.vstack((p1, p2, p3))
    angles = np.arctan2(points[:, 1] - centroid[1], points[:, 0] - centroid[0])
    indices = np.argsort(angles)
    
    # Check the orientation of the triangle and reverse the order of the points if necessary
    sorted_indices = indices.copy()
    v1 = points[sorted_indices[1]] - points[sorted_indices[0]]
    v2 = points[sorted_indices[2]] - points[sorted_indices[0]]
    cross = np.cross(v1, v2)
    if np.dot(cross, normal) < 0:
        sorted_indices[1], sorted_indices[2] = sorted_indices[2], sorted_indices[1]
    
    return sorted_indices


def write_input_file(nodal_table, elem_conn_table, file_name):
    print('Write to file ...')
    with open(file_name, 'w') as f:
        # Write the **geometry section
        f.write('***geometry\n')
        
        # Write the **node section
        f.write('**node\n')
        num_nodes = len(nodal_table)
        f.write('{} {}\n'.format(num_nodes, 3)) # Number of nodes and number of coordinates
        for node_id, x, y, z in nodal_table:
            f.write('{} {} {} {}\n'.format(int(node_id), x, y, z))
        
        # Write the **element section
        f.write('**element\n')
        num_elems = len(elem_conn_table)
        f.write('{}\n'.format(num_elems)) # Number of elements
        for elem_id, elem_type, *node_ids in elem_conn_table:
            f.write('{} s3d3 {} {}\n'.format(elem_id, elem_type, ' '.join(str(nid) for nid in node_ids)))
        
        # Write the ***return section
        f.write('***return\n')


def refine_mesh(nodal_table, element_connectivity):
	print('Refining mesh...')
	# Create new nodal and element tables
	new_nodal_table = nodal_table.copy()
	new_element_connectivity = []

	max_node_number = int(np.max(nodal_table[:, 0]))

	for element in element_connectivity:
		element_number, n0, n1, n2 = element.astype(int)

		# Get the coordinates of the triangle vertices
		v0, v1, v2 = nodal_table[nodal_table[:, 0] == n0][0][1:], \
		             nodal_table[nodal_table[:, 0] == n1][0][1:], \
		             nodal_table[nodal_table[:, 0] == n2][0][1:]

		# Calculate the midpoints of each edge
		mid01 = (v0 + v1) / 2
		mid12 = (v1 + v2) / 2
		mid20 = (v2 + v0) / 2

		# Check if the midpoints already exist in the nodal table
		if not np.any(np.all(new_nodal_table[:, 1:] == mid01, axis=1)):
			# Add new nodes to the nodal table
			max_node_number += 1
			n_mid01 = max_node_number
			new_nodal_table = np.vstack((new_nodal_table, [n_mid01, *mid01]))
		else:
			n_mid01 = int(new_nodal_table[np.all(new_nodal_table[:, 1:] == mid01, axis=1)][0][0])

		if not np.any(np.all(new_nodal_table[:, 1:] == mid12, axis=1)):
			max_node_number += 1
			n_mid12 = max_node_number
			new_nodal_table = np.vstack((new_nodal_table, [n_mid12, *mid12]))
		else:
			n_mid12 = int(new_nodal_table[np.all(new_nodal_table[:, 1:] == mid12, axis=1)][0][0])

		if not np.any(np.all(new_nodal_table[:, 1:] == mid20, axis=1)):
			max_node_number += 1
			n_mid20 = max_node_number
			new_nodal_table = np.vstack((new_nodal_table, [n_mid20, *mid20]))
		else:
			n_mid20 = int(new_nodal_table[np.all(new_nodal_table[:, 1:] == mid20, axis=1)][0][0])

		# Add new elements to the element connectivity table
		new_element_connectivity.extend([
		    [element_number * 4, n0, n_mid01, n_mid20],
		    [element_number * 4 + 1, n1, n_mid12, n_mid01],
		    [element_number * 4 + 2, n2, n_mid20, n_mid12],
		    [element_number * 4 + 3, n_mid01, n_mid12, n_mid20],
		])

	new_element_connectivity = np.array(new_element_connectivity)

	return new_nodal_table, new_element_connectivity


def unique_rows(arr):
    return np.unique(arr, axis=0)


def remove_duplicated_nodes(nodes, elements):
    unique_nodes, indices, inverse_indices = np.unique(nodes, axis=0, return_index=True, return_inverse=True)

    updated_elements = np.copy(elements)
    for i, row in enumerate(elements):
        updated_elements[i] = [inverse_indices[node_idx] for node_idx in row]

    return unique_nodes, updated_elements

def smoothing_mesh(nodal_table, element_connectivity_table):
	print('Smoothing mesh...')
	# Extract node coordinates and element connectivity
	node_coordinates = nodal_table[:, 1:]
	# # Find the index of the row that appears twice in nodal_table
	# _, indices = np.unique(node_coordinates, axis=0, return_index=True)
	# print(indices)
	element_connectivity = element_connectivity_table[:, 1:]
	# Get the centroid of the mesh
	centroid_old = np.mean(node_coordinates, axis=0)
	# Create a Trimesh object
	mesh = trimesh.Trimesh(vertices=node_coordinates, faces=element_connectivity-1)
	# Compute the area of the mesh
	area_old = mesh.area
	# Perform Laplacian smoothing
	normals = trimesh.smoothing.get_vertices_normals(mesh)
	# smoothed_mesh = trimesh.smoothing.dilate_slope(node_coordinates, element_connectivity-1, normals, 1e-8)
	smoothed_mesh = trimesh.smoothing.filter_laplacian(mesh, lamb=0.1, iterations=10)
	area_new = smoothed_mesh.area
	# Plot the mesh
	if False:
		smoothed_mesh.show()
	# Extract the smoothed node coordinates
	# nodal_table[:, 1:] = smoothed_mesh.vertices
	nodal_table_new = np.zeros((len(smoothed_mesh.vertices), 4))
	nodal_table_new[:, 0] = np.arange(1, len(smoothed_mesh.vertices)+1)
	nodal_table_new[:, 1:] = smoothed_mesh.vertices + 1
	# Scale the mesh to the original area
	nodal_table_new[:, 1:] *= np.sqrt(area_old / area_new)
	# Get the centroid of the smoothed mesh
	centroid_new = np.mean(nodal_table_new[:, 1:], axis=0)
	# Translate the mesh to the original centroid
	nodal_table_new[:, 1:] += centroid_old - centroid_new
	# Update the element connectivity table
	element_connectivity_table_new = np.zeros((len(smoothed_mesh.faces), 4))
	element_connectivity_table_new[:, 0] = np.arange(1, len(smoothed_mesh.faces)+1)
	element_connectivity_table_new[:, 1:] = smoothed_mesh.faces + 1

	return nodal_table_new, element_connectivity_table_new.astype(int)


def remesh(nodal_table, element_connectivity_table):
	print('Remeshing...')
	# Extract node coordinates and element connectivity
	node_coordinates = nodal_table[:, 1:]
	element_connectivity = element_connectivity_table[:, 1:]
	# Create a Trimesh object
	mesh = trimesh.Trimesh(vertices=node_coordinates, faces=element_connectivity-1)
	# Get vertices and faces
	vertices = mesh.vertices
	faces = mesh.faces
	# Remesh the mesh
	vertices_new, faces_new = trimesh.remesh.subdivide_loop(vertices, faces, iterations=2)
	# nodal_table[:, 1:] = smoothed_mesh.vertices
	nodal_table_new = np.zeros((len(vertices_new), 4))
	nodal_table_new[:, 0] = np.arange(1, len(vertices_new)+1)
	nodal_table_new[:, 1:] = vertices_new
	# Update the element connectivity table
	element_connectivity_table_new = np.zeros((len(faces_new), 4))
	element_connectivity_table_new[:, 0] = np.arange(1, len(faces_new)+1)
	element_connectivity_table_new[:, 1:] = faces_new + 1

	return nodal_table_new, element_connectivity_table_new.astype(int)

if __name__ == '__main__':
	file = './crack_face_1.geof'
	node, elecon = read_geof(file)
	# Refine the mesh
	# node, elecon = refine_mesh(node, elecon)
	# smoothing the mesh
	node, elecon = smoothing_mesh(node, elecon)
	# Write to file
	write_input_file(node, elecon, './crack_face_1_refined.geof')
