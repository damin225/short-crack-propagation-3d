import pandas as pd
import numpy as np
import re
# import matplotlib.pyplot as plt
import warnings
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
# import glob

#===================
class util:
#===================
	'''
	def __init__(self, snapshots, microinpt):
		# input file names
		self.snapshots = snapshots
		self.microinpt = microinpt
	'''

	def read_snapshots(self, path, compress=False):
		snapshots = list()
		# count the number of snapshots in the directory
		files = glob.glob('../snapshots/*')
		num_snapshots = len(files)
		print('Number of snapshots is %d' %num_snapshots)
		for i in range(num_snapshots):
			filename = path + '/sep' + str(i+1) +'.csv'
			if not compress:
				snapshots.append(pd.read_csv(filename, sep='\s*,\s*', engine='python'))
			else:
				df = pd.read_csv(filename, sep='\s*,\s*', engine='python')
				df = df.drop(['Crack', 'Pair'], axis=1)
				snapshot = pd.Series(df.values.ravel('C')).to_numpy()
				snapshots.append(snapshot)
		return snapshots


	def read_microinput(self, microinp, extra=True):
		'''
		microinp is the input file
		extra measn whether or not plotting the interfac extra elements
		'''
		# step1: read cards
		f = open(microinp)
		lineNum = []
		cards = []
		count = 0
		for tline in f:
			count += 1
			if '*' in tline:
				cards.append(tline.strip())
				lineNum.append(count)
		# step2: read in info based on cards
		cardNum = 0
		intPair = []
		intEle = []
		intExtra = []
		for card in cards:
			# Nodal table - 1
			if card.lower() == '*Nodal Coordinates'.lower():
				nodes = self.read_between_lines(f, lineNum[cardNum] + 1, lineNum[cardNum + 1] - 1)
			elif card.lower() == '*Interface Nodes'.lower():
				intPair.append(self.read_between_lines(f, lineNum[cardNum], lineNum[cardNum + 1] - 1))
			elif card.lower() == '*Interface Elements'.lower():
				intEle.append(self.read_between_lines(f, lineNum[cardNum] + 1, lineNum[cardNum + 1] - 1))
			elif card.lower() == '*Extra Interface Elements'.lower():
				intExtra.append(self.read_between_lines(f, lineNum[cardNum] + 1, lineNum[cardNum + 1] - 1))
			cardNum += 1
		# step 3: construct nodal table and elecon for interface nodes
		# nodal table
		intNodes = []
		for icrack in intPair:
			for ipair in icrack:
				master = nodes[int(ipair[1])-1]
				slave = nodes[int(ipair[2])-1]
				intNodes.append(node(master[0], master[1], master[2], master[3]))
				# intNodes.append(node(slave[0], slave[1], slave[2], slave[3], ismaster=False))
		# elecon
		elecon = []
		count = 0
		count_ele = 0
		for icrack in intEle:
			for ielecon in icrack:
				master_ele = [intPair[count][int(ielecon[i]) - 1][1] for i in range(1,4)]
				count_ele += 1
				elecon.append(element(count_ele, master_ele))
				# slave_ele = [intPair[count][int(ielecon[i]) - 1][2] for i in range(1,4)]
				# count_ele += 1
				# elecon.append(element(count_ele, slave_ele, ismaster=False))
			count += 1
		if extra:
			# add the contribution from interface extra nodes
			count = 0
			for icrack in intExtra:
				slave_nd = np.array([iint[2] for iint in intPair[count]])
				master_nd = np.array([iint[1] for iint in intPair[count]])
				for ielecon in icrack:
					count_ele += 1
					elecon.append(element(count_ele, ielecon[1:]))
					idx = np.isin(master_nd, ielecon[1:])
					idxele = np.isin(ielecon[1:], master_nd[idx])
					newele = np.array(ielecon[1:])
					newele[idxele] = slave_nd[idx]
					#count_ele += 1
					#elecon.append(element(count_ele, newele, ismaster=False))
				count += 1
		# reconstruct interface nodal table
		intNodesIdx = np.unique([i.nodes for i in elecon])
		numbering = [node.numbering for node in intNodes]
		boundary_nodes = []
		for idx in intNodesIdx:
			if nodes[idx - 1][0] not in numbering:
				intNodes.append(node(nodes[idx - 1][0], nodes[idx - 1][1], nodes[idx - 1][2], nodes[idx - 1][3], ismaster=True))
				boundary_nodes.append(node(nodes[idx - 1][0], nodes[idx - 1][1], nodes[idx - 1][2], nodes[idx - 1][3], ismaster=True))

		# renumber
		self.renumber(intNodes, elecon, intPair, boundary_nodes, Print=False)

		return intNodes, elecon, intPair, boundary_nodes


	# read between two line numbers
	def read_between_lines(self, f, start, end):
		f.seek(0)
		results = []
		for i, line in enumerate(f):
			if i >= start and i < end:
				try:
					results.append([float(i) for i in re.findall(r'[^,\s]+', line)])
				except:
					print("Error occurs at line: %s" % line)
		return results


	# plot mesh using polycollection 3D package
	def plotMesh(self, ax, nodes, elecon, col = 'w', show = True, alpha=0.3, edgecolors='k', linewidths=0.1):
		if isinstance(nodes, np.ndarray):
			nodes_np = nodes
		else:
			nodes_np = np.array([i.to_numpy() for i in nodes])
		elecon_np = np.array([ele.nodes for ele in elecon])
		# self.writeToAba(nodes_np, elecon_np)
		for i in range(len(elecon_np)):
			_, coords = self.find_coord(nodes_np, elecon_np[i, :])
			x = coords[:,0]
			y = coords[:,1]
			z = coords[:,2]
			pc = Poly3DCollection([list(zip(x,y,z))], edgecolors=edgecolors, facecolors=col, linewidths=linewidths, alpha=alpha)
			ax.add_collection3d(pc)  
			#ax.scatter(x,y,z)
		if show:
			plt.show()


	# plot mesh with contour
	def plotMeshContour(self, ax, nodes, nodes_deformed, elecon, cmp = 'plasma', show = True, alpha=0.3, edgecolors='k', linewidths=0.1, scale=10000):
		if isinstance(nodes, np.ndarray):
			nodes_np = nodes
		else:
			nodes_np = np.array([i.to_numpy() for i in nodes])
		if isinstance(nodes_deformed, np.ndarray):
			nodes_deformed_np = nodes_deformed
		else:
			nodes_deformed_np = np.array([i.to_numpy() for i in nodes_deformed])
		elecon_np = np.array([ele.nodes for ele in elecon])
		p = plt.get_cmap(cmp)
		avg_distance_lst = []
		# self.writeToAba(nodes_np, elecon_np)
		for i in range(len(elecon_np)):
			_, coords = self.find_coord(nodes_np, elecon_np[i, :])
			_, coords_deformed = self.find_coord(nodes_deformed_np, elecon_np[i, :])
			x = coords[:,0]
			y = coords[:,1]
			z = coords[:,2]
			# get the absolute deformed magnitude
			x_deformed = coords[:,0] - coords_deformed[:,0]
			y_deformed = coords[:,1] - coords_deformed[:,1]
			z_deformed = coords[:,2] - coords_deformed[:,2]
			distance = np.zeros(x_deformed.shape[0])
			for i in range(x_deformed.shape[0]):
				distance[i] = np.sqrt(x_deformed[i]**2 + y_deformed[i]**2 + z_deformed[i]**2)
			avg_distance = np.mean(distance)*scale
			avg_distance_lst.append(avg_distance)
			pc = Poly3DCollection([list(zip(x,y,z))], edgecolors=edgecolors, facecolors=p(avg_distance), linewidths=linewidths, alpha=alpha)
			ax.add_collection3d(pc)  
			#ax.scatter(x,y,z)
		if show:
			plt.show()
		return avg_distance_lst
	# write to Abaqus input file
	def writeToAba(self, nodes, elecon):
		with open('crack_face_from_mesh.inp', 'a') as inp:
			inp.write('*Node\n')
			for i in range(len(nodes)):
				inp.write('%d, %f, %f, %f\n' % (int(nodes[i, 0]), nodes[i, 1], nodes[i, 2], nodes[i, 3]))
			inp.write('*Element, type=CPS3\n')
			for i in range(len(elecon)):
				inp.write('%d, %d, %d, %d\n' % (i+1, int(elecon[i, 0]), int(elecon[i, 1]), int(elecon[i, 2])))


	# given node numbering. find the coordinate
	def find_coord(self, nodes, numbering):
		idx = np.isin(nodes[:, 0], numbering)
		return idx, np.array(nodes[idx, 1:])

	# add displacement to the mesh
	def add_disp(self, nodes, snapshot, intPair, scale=1., separate=True):
		if isinstance(nodes, np.ndarray):
			nodes_np = nodes
		else:
			nodes_np = np.array([i.to_numpy() for i in nodes])
		for _, row in snapshot.iterrows():
			master_node, slave_node = intPair[int(row['Crack']) - 1][int(row['Pair']) - 1][1:3]
			idx, _ = self.find_coord(nodes_np, master_node)
			if separate:
				# scale means the scaling factor, default 1
				nodes_np[idx, 1:] += np.array([row['X'], row['Y'], row['Z']]) * 0.5 * scale
				idx, _ = self.find_coord(nodes_np, slave_node)
				nodes_np[idx, 1:] -= np.array([row['X'], row['Y'], row['Z']]) * 0.5 * scale
			else:
				# scale means the scaling factor, default 1
				nodes_np[idx, 1:] += np.array([row['X'], row['Y'], row['Z']]) * scale
				idx, _ = self.find_coord(nodes_np, slave_node)
				nodes_np[idx, 1:] += np.array([row['X'], row['Y'], row['Z']]) * scale
		return nodes_np

	# renumber nodal table and elecon such that they are starting from 0
	# must be called in the constructor
	def renumber(self, nodes, elecon, intPair, boundary_nodes, Print=True):
		# this makes sure master nodes get renumbered first
		old_numbering = [node.numbering for node in nodes if node.ismaster]
		old_numbering = old_numbering + [node.numbering for node in nodes if not node.ismaster]
		# mapping
		warnings.filterwarnings("ignore")
		mapping = np.transpose(np.array([old_numbering, np.arange(1, len(old_numbering) + 1)]))
		for node in nodes:
			idx = np.isin(mapping[:, 0], node.numbering)
			node.numbering = mapping[idx, 1]
		for ele in elecon:
			idx = np.isin(mapping[:, 0], ele.nodes)
			ele.nodes = mapping[idx, 1]
		for node in boundary_nodes:
			idx = np.isin(mapping[:, 0], node.numbering)
			node.numbering = mapping[idx, 1]
		for pair in intPair[0]:
			idx = np.isin(mapping[:, 0], pair[1:3])
			pair[1:3] = mapping[idx, 1]
		# print to check
		if Print:
			print("after renumbering, the nodes:")
			print([node.numbering for node in nodes])
			print("after renumbering, the elecon:")
			print([ele.nodes for ele in elecon])
			print("after renumbering, the boundary nodes:")
			print([node.numbering for node in boundary_nodes])
			print("after renumbering, the intPair:")
			print(intPair[0])


	# Integrate function over the finite element mesh: \int f(y) dy = \int f(y) g(y) dy if g(y) == 1
	# f: nx1
	# MassMat: nxn
	# g: 1xn
	def integrate(self, MassMat, f):
		g = np.ones_like(f)
		return np.matmul(np.matmul(np.transpose(f), MassMat), g)


	# Direct read crack from geof file
	def read_geof(self, filename):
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
		# get lip data directly from faset data
		lip_data = np.unique(faset_data)


		# Renumber nodes if necessary
		old_node_ids = node_data[:, 0]
		new_node_ids = np.arange(1, len(node_data) + 1)
		if not np.array_equal(old_node_ids, new_node_ids):
		    print('Node numbering is not continuous')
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
		        for j, old_id in enumerate(element[2:]):
		            if old_id in id_map:
		                element_data[i][j+2] = id_map[old_id]
		
		# Load faset from file
		print('Faset (surface mesh) loaded from file ...')
		faset = np.loadtxt('./slave_faset.txt', dtype=int)
		
		# Write vertices and faces in abaqus format
		self.writeToAba(node_data[lip_data-1, :], faset_data)

		# Renumber the nodes in faset wrt the front node
		for i in range(faset_data.shape[0]):
			curr_line = faset_data[i, :]
			indices = np.where(np.isin(lip_data, curr_line))[0]
			faset_data[i,:] = indices
		return node_data, lip_data, faset_data.astype(int), nset_data
#============
class node:
#============

	# constructor
	def __init__(self, numbering, x, y, z, dim=3, ismaster=True):
		self.numbering = int(numbering)
		# master node or not 
		self.ismaster = ismaster
		if dim == 3:
			self.x = x
			self.y = y
			self.z = z
		elif dim == 2:
			x = self.x
			y = self.y
			z = 0
		else:
			raise ValueError('Make sure the dimension is 2 or 3')

	def to_numpy(self):
			return np.array([float(self.numbering), self.x, self.y, self.z])



#==============
class element:
#==============

	# constructor
	def __init__(self, numbering, nodes, eltype='S3', dim=3, ismaster=True):
		'''nodes: list of node objects'''
		self.numbering = int(numbering)
		self.eltype = eltype
		# master element or not 
		self.ismaster = ismaster
		if dim == 3 and eltype == 'S3':
			self.nodes = [int(inode) for inode in nodes]
		else:
			raise ValueError('Currently only support element type S3 and 3-D')

	def to_numpy(self):
		return np.array([self.numbering] + self.nodes)
