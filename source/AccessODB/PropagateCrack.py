from odbAccess import *
import numpy as np
from Parameters import *
import warnings
from scipy.spatial import KDTree
import pickle
import sys
import os
import time

#--------------------------------------------------------------Define global variables and functions here-------------------------------------------------------
# Ask the user to enter the filepath
# work_dir= input("Enter the working directory (with quotes): ")  

# Get filename and work_dir from arguments
work_dir = sys.argv[1] 
# If work dir is not ended with a slash, add a slash
if work_dir[-1] != '/':
	work_dir += '/' 
os.chdir(work_dir)

para = Parameters()

#--------------------------------------------------------------Define global variables and functions here-------------------------------------------------------



#--------------------------------------------------------------------computFIP and help functions---------------------------------------------------------------
def computeFIP(odb, frontSet, step='Step-1'):
	# Number of increments
	nFrames = len(odb.steps[step].frames)
	# Number of front nodes
	nNodes = len(frontSet.nodes[0])
	# Get max and min(-max) loading frame
	frameMax, frameMin = getMinMaxLoadingFrame(odb)
	# Loop over each node on the front
	frontSetWInfo = []
	# Get the coordinates of the front nodes
	coord = np.array([node.coordinates for node in frontSet.nodes[0]])
	# Arrange the points in ccw order
	# Compute the center
	center = np.mean(coord, axis=0)
	# Compute the angle between the center and the point (in degree)
	points_centered = coord - center
	angle = np.arctan2(points_centered[:, 1], points_centered[:, 0])
	# sort the data according to the angle
	idxccw = np.argsort(angle)
	coord_cp = coord[idxccw, :]
	# Compute arc length w.r.t the first point
	arc_length = compute_arc_length(coord_cp)
	# To improve efficiency, extract stress outside the loop
	stresses = []
	for iframe in range(nFrames):
		# stresses.append(getAvgVarAtFrame(odb, intPoints, varLabel='S', frame=iframe, nodeSet=frontSet))
		stress = getVarAtFrame(varLabel='S', frame=iframe, nodeSet=frontSet)
		# use deviatoric stress
		stress = compute_deviatoric(stress)
		# smooth stress
		stress = smoothen_stress_arc_length(stress, coord, idxccw, arc_length, std=0.04)
		stresses.append(stress)	
	# Get total strain at frameMax and frameMin
	strainMax = getVarAtFrame(varLabel='E', frame=frameMax, nodeSet=frontSet)
	strainMin = getVarAtFrame(varLabel='E', frame=frameMin, nodeSet=frontSet)
	node_processing_start = time.time()
	# Get elastic strain at frameMax and frameMin
	estrainMax = []; estrainMin = []
	for label in para.SDVLabel:
		estrainMax.append(getVarAtFrame(varLabel=label, frame=frameMax, nodeSet=frontSet))
		estrainMin.append(getVarAtFrame(varLabel=label, frame=frameMin, nodeSet=frontSet))
	# Compute plastic strain range 
	muMaxAll = np.transpose(strainMax) - np.squeeze(np.array(    ))
	muMinAll = np.transpose(strainMin) - np.squeeze(np.array(estrainMin))
	# smooth mu
	muMaxAll = smoothen_stress_arc_length(np.transpose(muMaxAll), coord, idxccw, arc_length, std=0.04)
	muMinAll = smoothen_stress_arc_length(np.transpose(muMinAll), coord, idxccw, arc_length, std=0.04)
	# Compute grain node set outside the loop
	cached_grain_node_sets = {igrain: set([x.label for x in odb.rootAssembly.nodeSets['GRAIN' + str(igrain+1)].nodes[0]]) for igrain in range(para.numGrain)}
	for inode in range(nNodes):
		node_processing_start = time.time()
		node = frontSet.nodes[0][inode]
		frontNode = FrontNode(node.label)
		frontNode.coord = node.coordinates
		# ------------------------------Plastic shear strain range at slip system--------------------------------------
		# Get slip system (slip direction (s) and slip plane normal (n)) at node
		s, n, inGrain = getSlipSystemAtNode(odb, node, cached_grain_node_sets)
		frontNode.s = s
		frontNode.n = n
		frontNode.inGrain = inGrain
		# Get muMin and muMax at node
		muMax = muMaxAll[inode, :]
		muMin = muMinAll[inode, :]
		muRange = muMax - muMin
		frontNode.muMax = muMax
		frontNode.muMin = muMin
		# Compute plastic shear strain range \Delta\gamma^{P} for each slip system
		# The proecudre is proposed by [William D. Musinski and David L. McDowell (2016, Acta Materialia)]
		gammaRange = np.zeros(s.shape[1])
		muRangeFull = voigt2Full(muRange)
		for islip in range(s.shape[1]):
			gammaRange[islip] = 2.0 * np.matmul(np.matmul(np.transpose(n[:, islip]), muRangeFull), s[:, islip])
		frontNode.gammaRange = gammaRange
		# --------------------------------Max normal stress at slip system----------------------------------------------
		# Loop over each frame
		stressNormalAllFrame = np.zeros((nFrames, n.shape[1]))
		for iframe in range(nFrames):
			# # All stress
			allStresses = stresses[iframe]
			# # Stress at node
			stress = allStresses[inode, :]
			# stress = stresses[iframe][inode, :]
			frontNode.stress.append(stress)
			stressFull = voigt2Full(stress)
			for islip in range(n.shape[1]):
				stressNormalAllFrame[iframe, islip] = np.matmul(np.matmul(np.transpose(n[:, islip]), stressFull), n[:, islip])
		stressNormalMax = stressNormalAllFrame.max(axis=0)
		frontNode.stressNormalMax = stressNormalMax
		# --------------------------------------------------FIP---------------------------------------------------------
		FIP = np.zeros(n.shape[1])
		for islip in range(n.shape[1]):
			FIP[islip] = gammaRange[islip] / 2.0 * (1.0 + para.kprime * stressNormalMax[islip] / para.yieldStress)
		frontNode.FIP = FIP
		# Append to the node list
		frontSetWInfo.append(frontNode)
		
	return frontSetWInfo




def compute_arc_length_slow(coord, point, close_loop=True):
    coord_cp = coord.copy()
    # Arrange the points in ccw order
    # Compute the center
    center = np.mean(coord_cp, axis=0)
    # Compute the angle between the center and the point (in degree)
    points_centered = coord_cp - center
    angle = np.arctan2(points_centered[:, 1], points_centered[:, 0])
    # sort the data according to the angle
    idxccw = np.argsort(angle)
    angle = angle[idxccw]
    coord_cp = coord_cp[idxccw, :]
    # Rearrange coord such that the point is the first point
    idx = np.where(np.all(coord_cp==point,axis=1))[0][0]
    coord_cp = np.concatenate((coord_cp[idx:, :], coord_cp[0:idx, :]), axis=0)
    # modify idxccw
    idxccw = np.concatenate((idxccw[idx:], idxccw[0:idx]), axis=0)
    # Compute the arc length
    arc_length = np.zeros(coord_cp.shape[0])
    for i in range(1, coord.shape[0]):
        arc_length[i] = arc_length[i-1] + np.sqrt((coord_cp[i, 0] - coord_cp[i-1, 0])**2 + \
                                                  (coord_cp[i, 1] - coord_cp[i-1, 1])**2 + \
                                                  (coord_cp[i, 2] - coord_cp[i-1, 2])**2)
    # Total length
    total_length = arc_length[-1] + np.sqrt((coord_cp[0, 0] - coord_cp[-1, 0])**2 + \
                                            (coord_cp[0, 1] - coord_cp[-1, 1])**2 + \
                                            (coord_cp[0, 2] - coord_cp[-1, 2])**2)
    half_length = total_length / 2.0
    # Modify the arc length such that if larger than half_length, use total_length - arc_length
    if close_loop:
        arc_length[arc_length > half_length] = total_length - arc_length[arc_length > half_length]
    # Average arc length
    avg_arc_length = total_length / (coord_cp.shape[0] - 1)
    return idxccw, arc_length, avg_arc_length


def compute_arc_length(coord):
    arc_length = np.zeros(coord.shape[0])
    # Compute the arc length
    for i in range(0, coord.shape[0]-1):
        arc_length[i] = np.sqrt((coord[i+1, 0] - coord[i, 0])**2 + \
                                (coord[i+1, 1] - coord[i, 1])**2 + \
                                (coord[i+1, 2] - coord[i, 2])**2)
    arc_length[-1] = np.sqrt((coord[0, 0] - coord[-1, 0])**2 + \
                             (coord[0, 1] - coord[-1, 1])**2 + \
                             (coord[0, 2] - coord[-1, 2])**2)
    return arc_length


def compute_arc_length_for_point(coord, point, idxccw, arc_length, close_loop=True):
    coord_cp = coord[idxccw, :]
    idxccw_cp = idxccw.copy()
    arc_length_cp = arc_length.copy()
    # Rearrange coord such that the point is the first point
    idx = np.where(np.all(coord_cp==point, axis=1))[0][0]
    coord_cp = np.concatenate((coord_cp[idx:, :], coord_cp[0:idx, :]), axis=0)
    # modify idxccw
    idxccw_cp = np.concatenate((idxccw_cp[idx:], idxccw_cp[0:idx]), axis=0)
    # adjust the arc length
    arc_length_cp = np.concatenate((arc_length_cp[idx:], arc_length_cp[0:idx]), axis=0)
    # Compute accumulated arc length
    arc_length_cum = np.cumsum(arc_length_cp)
    # Total length
    total_length = arc_length_cum[-1]
    half_length = total_length / 2.0
    # Modify the arc length
    arc_length_cum[1:] = arc_length_cum[:len(arc_length_cum)-1]
    arc_length_cum[0] = 0.0
    # Modify the arc length such that if larger than half_length, use total_length - arc_length
    if close_loop:
        arc_length_cum[arc_length_cum > half_length] = total_length - arc_length_cum[arc_length_cum > half_length]
    # Average arc length
    avg_arc_length = total_length / (coord_cp.shape[0] - 1)
    return idxccw_cp, arc_length_cum, avg_arc_length


def smoothen_stress_arc_length(stress, coord, idxccw, arc_length, factor=8, std=None):
    # Loop over all points
    stress_avg = []
    for i, point in enumerate(coord):
        # Compute the arc length
        idxccw_cp, arc_length_cum, h = compute_arc_length_for_point(coord, point, idxccw, arc_length)
        # std
        if std is None:
            h = h * factor
        else:
            # Dictate the std
            h = std
        # Compute the weight for each point based on the distance from a normal distribution
        weight = np.exp(-arc_length_cum**2 / (2.0 * h**2))
        # normalize the weight
        weight /= np.sum(weight)
        # compute the weighted average of the stress
        stress_avg.append(np.sum(stress[idxccw_cp, :] * weight[:, np.newaxis], axis=0))
    return np.array(stress_avg)



def smoothen_stress_arc_length_slow(stress, coord, factor=8, std=None):
    # Loop over all points
    stress_avg = []
    for i, point in enumerate(coord):
        # Compute the arc length
        idxccw, arc_length, h = compute_arc_length_slow(coord, point)
        # std
        if std is None:
            h = h * factor
        else:
            # Dictate the std
            h = std
        # Compute the weight for each point based on the distance from a normal distribution
        weight = np.exp(-arc_length**2 / (2.0 * h**2))
        # normalize the weight
        weight /= np.sum(weight)
        # compute the weighted average of the stress
        stress_avg.append(np.sum(stress[idxccw, :] * weight[:, np.newaxis], axis=0))
    return np.array(stress_avg)


def absmaxND(a, axis=None):
    amax = a.max(axis)
    amin = a.min(axis)
    return np.where(-amin > amax, amin, amax)


def getVarAtFrame(varLabel, frame, nodeSet, position=ELEMENT_NODAL, step='Step-1'):
	# Abaqus does the extrapolation
	if position == NODAL:
		return np.array([value.data for value in odb.steps[step].frames[frame].fieldOutputs[varLabel].getSubset(region=nodeSet, position=position).values])
	else:
		# Reference: https://stackoverflow.com/questions/42783385/max-stress-node/43175485#43175485
		field = odb.steps[step].frames[frame].fieldOutputs[varLabel].getSubset(position=position, region=nodeSet)
		values = field.bulkDataBlocks[0].data
		nodeLabels = field.bulkDataBlocks[0].nodeLabels
		# Utilizing NumPy's advanced indexing and broadcasting for efficient computation
		NodeLabels_unique, unq_idx = np.unique(nodeLabels, return_inverse=True)
		Values_Averaged = np.bincount(unq_idx, weights=values.reshape(-1, values.shape[-1])[:, 0]) / np.bincount(unq_idx)
		for i in range(1, values.shape[1]):
			column_sum = np.bincount(unq_idx, weights=values[:, i])
			Values_Averaged = np.vstack((Values_Averaged, column_sum / np.bincount(unq_idx)))

		return Values_Averaged.T  # Transpose to match the expected shape


def getAvgVarAtFrame(odb, intPoints, varLabel, frame, nodeSet, step='Step-1'):
	# Get field
	data = np.array([value.data for value in odb.steps[step].frames[frame].fieldOutputs[varLabel].values])
	# Create an empty array to store the averaged data
	avgData = []
	# Loop over each node in the node set
	for node in nodeSet.nodes[0]:
		# Get the coordinates at node
		coord = node.coordinates
		# find points that are within a sphere of radius r and center c
		cl = 0.005 # charateristic length of the elements
		idx, dist = findInSphere(coord, cl*2, intPoints)
		# Get the distance weighted value of the data
		weight = np.exp(-dist**2 / (2.0 * (cl*2)**2))
		weight /= np.sum(weight)
		# Compute the weighted average
		avgData.append(np.sum(data[idx, :] * weight[:, np.newaxis], axis=0))
	# Return the averaged data
	return np.array(avgData)
		


# find the points within a sphere of radius r and center c, return the index and distance
def findInSphere(center, radius, points):
	# find the points within a sphere of radius r and center c
	dist = np.sqrt((points[:, 0] - center[0])**2 + (points[:, 1] - center[1])**2 + (points[:, 2] - center[2])**2)
	return np.where(dist < radius)[0], dist[dist < radius]
					

def getMinMaxLoadingFrame(odb, step='Step-1'):
	# Throw a warning for future developement, currently it is only for max tenson and max compression
	warnings.warn("function: getMinMaxLoadingFrame || version 0.0 || currently only support cyclic uniaxial loading with total time=1s")
	step = odb.steps[step]
	time = np.array([frame.frameValue for frame in step.frames])
	# Find frame ~= 0.25s, that is when the sample is loaded in max tension
	frameMax, timeMax = findNearest(time, 0.25)
	# Find frame ~= 0.75s, that is when the sample is loaded in max compression
	frameMin, timeMin = findNearest(time, 0.50)
	return frameMax, frameMin


def findNearest(array, value):
	array = np.asarray(array)
	idx = (np.abs(array - value)).argmin()
	return idx, array[idx]


def getSlipSystemAtNode(odb, node, cached_grain_node_sets):
	# Identify in which grain the node is (potentially multiple grains)
	inGrain = identifyNodeInGrain(odb, node, cached_grain_node_sets)
	# Based on texture, rotate the slip system. For node that at the grain boundary, accumulate all systems
	for i, igrain in enumerate(inGrain):
		# Get the texture of the grains, convert them to rotation matrix
		orientation = para.Texture[igrain-1, :]
		rot = euler2rot(orientation)
		# Rotate the ref slip system
		if i == 0:
			s = np.matmul(rot, para.s)
			n = np.matmul(rot, para.n)
		else:
			s = np.hstack((s, np.matmul(rot, para.s)))
			n = np.hstack((n, np.matmul(rot, para.n)))
	return s, n, inGrain


def identifyNodeInGrain(odb, node, cached_grain_node_sets):
    inGrain = []
    for igrain in range(para.numGrain):
        if node.label in cached_grain_node_sets[igrain]:
            inGrain.append(igrain + 1)
    return np.array(inGrain)


# Inherit from CPFE code
def euler2rot(angle):
	sps = np.sin(angle[0])
	cps = np.cos(angle[0])
	sth = np.sin(angle[1])
	cth = np.cos(angle[1])
	sph = np.sin(angle[2])
	cph = np.cos(angle[2])
	# Bunge convention
	crot = np.zeros((3,3))
	crot[0,0] = cph*cps - sps * sph * cth
	crot[0,1] =  -cps * sph - sps * cph * cth
	crot[0,2] =  sps * sth
	crot[1,0] =  sps * cph + cps * sph * cth
	crot[1,1] = -sps * sph + cps * cph * cth
	crot[1,2] =  -cps * sth
	crot[2,0] =  sph * sth
	crot[2,1] =  cph*sth
	crot[2,2] =  cth
	return crot


def voigt2Full(tensor):
	Out = np.zeros((3,3))
	Out[0,0] = tensor[0]
	Out[1,1] = tensor[1]
	Out[2,2] = tensor[2]
	Out[0,1] = 0.5 * tensor[3]
	Out[1,0] = 0.5 * tensor[3]
	Out[0,2] = 0.5 * tensor[4]
	Out[2,0] = 0.5 * tensor[4]
	Out[1,2] = 0.5 * tensor[5]
	Out[2,1] = 0.5 * tensor[5]
	return Out
#--------------------------------------------------------------------computFIP and help functions---------------------------------------------------------------



#-------------------------------------------------------------------computdadN and help functions---------------------------------------------------------------
def computedadN(odb, frontSet, step='Step-1'):
	# Number of increments
	nFrames = len(odb.steps[step].frames)
	# Number of front nodes
	nNodes = len(frontSet.nodes[0])
	# To improve efficiency, extract INTNODEWITHDOUBLE 
	# intNodesWithDouble= odb.rootAssembly.nodeSets['INTNODEWITHDOUBLE']
	# Get max and min(-max) loading frame
	frameMax, frameMin = getMinMaxLoadingFrame(odb)
	# Loop over each node on the front
	deltaCTD = []
	dadN = []
	# Compute \Delta CTD for each node
	# Read locations
	CTDPosition = np.loadtxt('./intersectPts.txt')
	deltaCTD = computeDeltaCTD(odb, CTDPosition, frameMax, frameMin)
	dadN = [dadNDef(ideltaCTD) for ideltaCTD in deltaCTD]
	return deltaCTD, np.array(dadN)


def computeDeltaCTD(odb, CTDPosition, frameMax, frameMin):
	interpolatedDispMaxSlave, interpolatedDispMinSlave, inEleSlave =  interpolateFromPosition(odb, CTDPosition, frameMax, frameMin, elset='SLAVE_ELSET')
	interpolatedDispMaxMaster, interpolatedDispMinMaster, inEleSlave =  interpolateFromPosition(odb, CTDPosition, frameMax, frameMin, elset='MASTER_ELSET')
	CTDMax = interpolatedDispMaxMaster - interpolatedDispMaxSlave
	CTDMin = interpolatedDispMinMaster - interpolatedDispMinSlave
	# Save the data for debugging
	np.savetxt('interpolatedDispMaxSlave.txt', interpolatedDispMaxSlave)
	np.savetxt('interpolatedDispMinSlave.txt', interpolatedDispMinSlave)
	np.savetxt('interpolatedDispMaxMaster.txt', interpolatedDispMaxMaster)
	np.savetxt('interpolatedDispMinMaster.txt', interpolatedDispMinMaster)
	np.save('CTDMax.npy', CTDMax)
	np.save('CTDMin.npy', CTDMin)
	deltaCTD = np.linalg.norm((CTDMax - CTDMin), axis=1)
	return deltaCTD
	# np.save('interpolatedDisp.npy', interpolatedDisp)
	# np.save('inEle.npy', inEle)


def interpolateFromPosition(odb, positions, frameMax, frameMin, elset='SLAVE_ELSET',):
	# Get the mesh object from the ODB
	mesh = odb.rootAssembly.instances['PART-1-1'].elementSets[elset]
	nodeAll = odb.rootAssembly.nodeSets[' ALL NODES'].nodes[0]
	displacementsMax = getVarAtFrame(varLabel='U', frame=frameMax, nodeSet=odb.rootAssembly.nodeSets[' ALL NODES'], position=NODAL)
	displacementsMin = getVarAtFrame(varLabel='U', frame=frameMin, nodeSet=odb.rootAssembly.nodeSets[' ALL NODES'], position=NODAL)
	# Array to return
	interpolatedDispMax = []
	interpolatedDispMin = []
	inEle = []
	# Precompute values that are constant for each element
	element_coordinates = [[nodeAll[nodeLabel - 1].coordinates for nodeLabel in element.connectivity] for element in mesh.elements]
	element_displacements_max = [displacementsMax[np.array(element.connectivity) - 1, :] for element in mesh.elements]
	element_displacements_min = [displacementsMin[np.array(element.connectivity) - 1, :] for element in mesh.elements]
	for position in positions:
		displacementAtPosMax = np.zeros(3)
		displacementAtPosMin = np.zeros(3)
		count = 0
		# Iterate over each element
		for coordinates, displacementMax, displacementMin in zip(element_coordinates, element_displacements_max, element_displacements_min):
			if pointInside(position, coordinates[0:4]):
				count += 1
				displacementAtPosMax += tetrahedron_interpolate_fem(position, coordinates, displacementMax)
				displacementAtPosMin += tetrahedron_interpolate_fem(position, coordinates, displacementMin)
				inEle.append(coordinates)
		try:
			interpolatedDispMax.append(displacementAtPosMax/count)
			interpolatedDispMin.append(displacementAtPosMin/count)
		except:
			print('Point [%f, %f, %f] not found within any elements, adjust to larger tolerance' %(position[0], position[1], position[2]))
			# look it up again with larger tolerance
			displacementAtPosMax = np.zeros(3)
			displacementAtPosMin = np.zeros(3)
			count = 0
			# Iterate over each element
			for coordinates, displacementMax, displacementMin in zip(element_coordinates, element_displacements_max, element_displacements_min):
				if pointInside(position, coordinates[0:4]):
					count += 1
					displacementAtPosMax += tetrahedron_interpolate_fem(position, coordinates, displacementMax)
					displacementAtPosMin += tetrahedron_interpolate_fem(position, coordinates, displacementMin)
					inEle.append(coordinates)
			interpolatedDispMax.append(displacementAtPosMax/count)
			interpolatedDispMin.append(displacementAtPosMin/count)
		
	return np.array(interpolatedDispMax), np.array(interpolatedDispMin), np.array(inEle)



def compute_deviatoric(stress_matrix):
    # Number of stress states
    n = stress_matrix.shape[0]
    
    # Create an empty matrix for deviatoric stresses
    deviatoric_stress = np.zeros_like(stress_matrix)
    
    for i in range(n):
        # Compute trace of the stress tensor for the i-th stress state
        trace_sigma = stress_matrix[i, 0] + stress_matrix[i, 1] + stress_matrix[i, 2]

        # Compute deviatoric components for the i-th stress state
        deviatoric_stress[i, 0] = stress_matrix[i, 0] - trace_sigma / 3.0
        deviatoric_stress[i, 1] = stress_matrix[i, 1] - trace_sigma / 3.0
        deviatoric_stress[i, 2] = stress_matrix[i, 2] - trace_sigma / 3.0
        deviatoric_stress[i, 3] = stress_matrix[i, 3]  # sigma_12 remains unchanged
        deviatoric_stress[i, 4] = stress_matrix[i, 4]  # sigma_23 remains unchanged
        deviatoric_stress[i, 5] = stress_matrix[i, 5]  # sigma_31 remains unchanged
        
    return deviatoric_stress

# def is_point_inside_quadratic_tet(position, tet_nodes, tol=1e-12):
#     """
#     Check if a point is inside a quadratic tetrahedron defined by 10 nodes.

#     Args:
#         position (numpy.ndarray): Point to check, 1D numpy array with shape (3,)
#         tet_nodes (list of numpy.ndarray): Tetrahedron nodes, list of 10 numpy arrays each with shape (3,)
#         tol (float): Tolerance for numerical precision, default 1e-12.

#     Returns:
#         bool: True if the point is inside the tetrahedron, False otherwise.
#     """
#     # Define the indices of the vertices of the tetrahedron
#     A, B, C, D, E, F, G, H, I, J = tet_nodes

#     # Define the vectors from vertex A to vertices B, C, D, E, F, G, H, I, J
#     v0 = B - A
#     v1 = C - A
#     v2 = D - A
#     v3 = E - A
#     v4 = F - A
#     v5 = G - A
#     v6 = H - A
#     v7 = I - A
#     v8 = J - A

#     # Define the vector from vertex A to the point
#     u = position - A

#     # Calculate the scalar triple products of the vectors
#     T0 = np.dot(v1, np.cross(v2, v3))
#     T1 = np.dot(v2, np.cross(v0, v4))
#     T2 = np.dot(v0, np.cross(v1, v5))
#     T3 = np.dot(v6, np.cross(v7, v8))
#     T4 = np.dot(v7, np.cross(v6, v5))
#     T5 = np.dot(v8, np.cross(v5, v4))
#     U0 = np.dot(u, np.cross(v2, v3))
#     U1 = np.dot(u, np.cross(v0, v4))
#     U2 = np.dot(u, np.cross(v1, v5))

#     # Calculate the barycentric coordinates of the point with respect to the tetrahedron
#     w0 = T0 + 2*T1 + 2*T2 + U0
#     w1 = T0 + 2*T2 + 2*T1 + U1
#     w2 = T0 + 2*T1 + 2*T2 + U2
#     w3 = -T3 - U0 - U1 - U2
#     w4 = -T4 - U0 - U2
#     w5 = -T5 - U1 - U2

#     # Check if the point is inside the tetrahedron
#     return w0 >= -tol and w1 >= -tol and w2 >= -tol and w3 >= -tol and w4 >= -tol and w5 >= -tol and (w0 + w1 + w2 + w3 + w4 + w5) <= 1 + tol



def is_point_inside_tet(position, tet_vertices, tol=1e-12):
    """
    Check if a point is inside a tetrahedron.

    Args:
        position (numpy.ndarray): Point to check, 1D numpy array with shape (3,)
        tet_vertices (list of numpy.ndarray): Tetrahedron vertices, list of 4 numpy arrays each with shape (3,)
        tol (float): Tolerance for numerical precision, default 1e-12.

    Returns:
        bool: True if the point is inside the tetrahedron, False otherwise.
    """
    A = tet_vertices[0]
    B = tet_vertices[1]
    C = tet_vertices[2]
    D = tet_vertices[3]
    v0 = B - A
    v1 = C - A
    v2 = D - A
    u = position - A
    det = np.dot(v0, np.cross(v1, v2))
    if det == 0:
        return False
    w0 = np.dot(u, np.cross(v1, v2)) / det
    w1 = np.dot(v0, np.cross(u, v2)) / det
    w2 = np.dot(v0, np.cross(v1, u)) / det
    return w0 >= -tol and w1 >= -tol and w2 >= -tol and (w0 + w1 + w2) <= 1+tol


def point_in_tetrahedron(pt, tetrahedron, epsilon=1e-8):
    """
    Checks if a point is inside a tetrahedron.

    Args:
        pt (list, tuple or numpy.array): The point to check (x, y, z).
        tetrahedron (list): A list of four points representing the tetrahedron vertices.
        epsilon (float): A small positive number to account for precision issues (default is 1e-12).

    Returns:
        bool: True if the point is inside the tetrahedron, otherwise False.
    """
    # Convert input to numpy arrays
    pt = np.array(pt)
    tetrahedron = [np.array(vertex) for vertex in tetrahedron]
    # Compute the matrix A
    A = np.ones((4, 4))
    A[:, :-1] = np.vstack(tetrahedron)
    # Compute the b vector
    b = np.append(pt, 1)
    # Solve the linear system of equations
    try:
        l = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        # The system is singular, the point is on the boundary or outside the tetrahedron
        return False
    # Check if the barycentric coordinates are within the acceptable range
    return all(0 - epsilon <= coord <= 1 + epsilon for coord in l)


def tetraCoord(A,B,C,D):
	# Almost the same as Hugues' function, 
	# except it does not involve the homogeneous coordinates.
	v1 = B-A ; v2 = C-A ; v3 = D-A
	mat = np.array((v1,v2,v3)).T
	# mat is 3x3 here
	M1 = np.linalg.inv(mat)
	return(M1)

def pointInside(p, tet_vertices, tol=1e-4):
	# Find the transform matrix from orthogonal to tetrahedron system
	v1 = tet_vertices[0]
	v2 = tet_vertices[1]
	v3 = tet_vertices[2]
	v4 = tet_vertices[3]
	M1 = tetraCoord(v1,v2,v3,v4)
	# apply the transform to P (v1 is the origin)
	newp = M1.dot(p-v1)
	# if np.linalg.norm(p-np.array([0.385430, 0.442699, -0.011096])) < 1e-4:
	# 	if np.linalg.norm(v1-np.array([0.381350994,  0.452423006, -0.00783399958])) < 1e-4:
	# 		print(tet_vertices)
	# 		print(element)
	# 		print(nodes)
	# 		print(newp)
	# perform test
	return (np.all(newp>=-tol) and np.all(newp <=(1+tol)) and np.sum(newp)<=(1+tol))


def tetrahedron_interpolate_fem(point, vertices, displacements):
    # Utilize NumPy's vectorized operations for calculations
    # Calculate the relative position of the vertices to the first vertex
    rel_vertices = vertices[1:] - vertices[0]
    # Compute the inverse of the matrix for shape function coefficients
    V_inv = np.linalg.inv(rel_vertices.T)
    # Compute coefficients for shape functions
    coeffs = V_inv.dot(point - vertices[0])
    # Compute the shape functions at the given point
    N = np.hstack([1 - np.sum(coeffs), coeffs])
    # Interpolate the displacement field using the shape function values
    u_interp = N.dot(displacements)
    return u_interp



def tetrahedron_quadratic_interpolate_fem(point, vertices, displacements):
    # point: a numpy array of shape (3,) containing the coordinates of the point to interpolate
    # vertices: a numpy array of shape (10, 3) containing the coordinates of the tetrahedron vertices
    # displacements: a numpy array of shape (10, 3) containing the displacement vectors at the tetrahedron vertices

    # extract the x, y, and z coordinates of the vertices and displacements
    x1, y1, z1 = vertices[0]
    x2, y2, z2 = vertices[1]
    x3, y3, z3 = vertices[2]
    x4, y4, z4 = vertices[3]

    # compute the volumeric coordinate of the query point
    Jac = np.array([[1, 1, 1, 1], [x1, x2, x3, x4], [y1, y2, y3, y4], [z1, z2, z3, z4]])
    rhs = np.array([1, point[0], point[1], point[2]])
    L1, L2, L3, L4 = np.linalg.solve(Jac, rhs)

    # shape functions
    N1 = (2 * L1 - 1) * L1
    N2 = (2 * L2 - 1) * L2
    N3 = (2 * L3 - 1) * L3
    N4 = (2 * L4 - 1) * L4
    N5 = 4 * L2 * L3
    N6 = 4 * L1 * L3
    N7 = 4 * L1 * L2
    N8 = 4 * L1 * L4
    N9 = 4 * L2 * L4
    N10 = 4 * L3 * L4

    # interpolate the displacement field using the shape function values and vertex displacement values
    u_interp = N1 * displacements[0] + N2 * displacements[1] + N3 * displacements[2] + N4 * displacements[3] + \
    		   N5 * displacements[4] + N6 * displacements[5] + N7 * displacements[6] + N8 * displacements[7] + \
    		   N9 * displacements[8] + N10 * displacements[9]
    return u_interp


def shape_functions(xi, eta, zeta):
    N = np.zeros(10)
    N[0] = (1 - xi - eta - zeta) * (2 * (1 - xi - eta - zeta) - 1)
    N[1] = xi * (2 * xi - 1)
    N[2] = eta * (2 * eta - 1)
    N[3] = zeta * (2 * zeta - 1)
    N[4] = 4 * xi * (1 - xi - eta - zeta)
    N[5] = 4 * xi * eta
    N[6] = 4 * eta * (1 - xi - eta - zeta)
    N[7] = 4 * zeta * (1 - xi - eta - zeta)
    N[8] = 4 * xi * zeta
    N[9] = 4 * eta * zeta
    return N

def barycentric_coords(point, tetra_coords):
    V = np.column_stack((tetra_coords[1] - tetra_coords[0], 
                         tetra_coords[2] - tetra_coords[0], 
                         tetra_coords[3] - tetra_coords[0]))
    invV = np.linalg.inv(V)
    bary_coords = np.dot(invV, point - tetra_coords[0])
    return np.append([1 - np.sum(bary_coords)], bary_coords)


def interpolate_displacement(point, tetra_coords, displacements):
    bary_coords = barycentric_coords(point, tetra_coords)
    shape_func = shape_functions(*bary_coords[1:])
    return np.dot(shape_func, displacements)


def jacobian_tet(vertices):
    # vertices: a numpy array of shape (4, 3) containing the coordinates of the tetrahedron vertices

    # extract the x, y, and z coordinates of the vertices
    x1, y1, z1 = vertices[0]
    x2, y2, z2 = vertices[1]
    x3, y3, z3 = vertices[2]
    x4, y4, z4 = vertices[3]

    # compute the jacobian matrix
    J = np.array([[x2-x1, x3-x1, x4-x1],
                  [y2-y1, y3-y1, y4-y1],
                  [z2-z1, z3-z1, z4-z1]])

    return J


def tetrahedron_interpolate(p, u, x):
    """
    Interpolate displacement field for an arbitrary point within a tetrahedron.
    
    Parameters:
    p (numpy array): 4 x 3 array of the coordinates of the vertices of the tetrahedron.
    u (numpy array): 4 x 3 array of the displacement values at each vertex of the tetrahedron.
    x (numpy array): 3 x 1 array of the coordinates of the point where the displacement field is to be interpolated.
    
    Returns:
    numpy array: 3 x 1 array of the interpolated displacement value at the point x.
    """
    # Compute the barycentric coordinates of x
    v1 = p[1] - p[0]
    v2 = p[2] - p[0]
    v3 = p[3] - p[0]
    m = np.vstack([v1, v2, v3])
    b = x - p[0]
    barycentric_coords = np.linalg.solve(m, b)
    barycentric_coords = np.append(barycentric_coords, 1.0 - np.sum(barycentric_coords))
    
    # Interpolate the displacement value at x
    displacement = np.zeros((3,1))
    for i in range(4):
        displacement += barycentric_coords[i] * u[i].reshape((3,1))
        
    return displacement


def dadNDef(deltaCTD):
	dadN = para.phi * macaulay(deltaCTD - para.deltaCTDTh)
	return dadN


def macaulay(x):
	if x > 0.:
		return x
	else:
		return 0.
#-------------------------------------------------------------------computdadN and help functions---------------------------------------------------------------



#----------------------------------------------------------------------other utility functions------------------------------------------------------------------
def saveObject(obj, filename):
	with open(filename, 'wb') as outp:  # Overwrites any existing file.
		pickle.dump(obj, outp, pickle.HIGHEST_PROTOCOL)


def loadObject(filename):
	file = open(filename,'rb')
	obj = pickle.load(file)
	return obj


def getDirection(frontNode):
	# To correct the slip system direction that is pointing "inwards"
	# Load CTD positions
	CTDPosition = np.loadtxt('./intersectPts.txt')
	FrontNodePosition = np.loadtxt('./frontNodeCoord.txt')
	directions = []
	centroid = np.mean(FrontNodePosition, axis=0)
	for inode, node in enumerate(frontNode):
		ptBehindNode = CTDPosition[findByCoord(FrontNodePosition, node.coord), :]
		vecInwards = ptBehindNode - node.coord

		# FIP = node.FIP
		
		# idx = np.argmax(np.abs(FIP))
		# direction = node.s[:, idx]

		FIP = node.FIP

		# if len(FIP) > 30:
		# 	FIP = np.array([FIP[i:i+12] for i in range(0, len(FIP), 30)])
		# 	# flatten the array
		# 	FIP = FIP.flatten()
		# else:
		# 	FIP = FIP[0:12]

		# if len(FIP) > 30:
		# 	for i in range(0, len(FIP), 30):
		# 		FIP[i+13:i+30] = FIP[i+13:i+30] *0.5
		# else:
		# 	FIP[13:] = FIP[13:]*0.5
		
		# idx = np.argmax(np.abs(FIP))
		# direction = node.s[:, idx]

		# node.s = node.s[0:12]

		# Create a dictionary with slip system as key and FIP as value
		# slipSystemFIP = {}
		# direction = np.zeros(3)
		# for i in range(len(FIP)):
		# 	if sameSide(vecInwards, node.s[:, i]):
		# 		# check if the slip system is already in the dictionary
		# 		if tuple(-np.round(node.s[:, i], 2)) in slipSystemFIP:
		# 			slipSystemFIP[tuple(-np.round(node.s[:, i], 2))] += abs(FIP[i])
		# 		else:
		# 			slipSystemFIP[tuple(-np.round(node.s[:, i], 2))] = abs(FIP[i])
		# 	else:
		# 		# check if the slip system is already in the dictionary
		# 		if tuple(np.round(node.s[:, i], 2)) in slipSystemFIP:
		# 			slipSystemFIP[tuple(np.round(node.s[:, i], 2))] += abs(FIP[i])
		# 		else:
		# 			slipSystemFIP[tuple(np.round(node.s[:, i], 2))] = abs(FIP[i])
		# 	# return the slip system with the largest FIP
		# 	direction = max(slipSystemFIP, key=slipSystemFIP.get)

		# Print infor for debugging
		# if node.nodeID in [4457, 4650, 4459]:
		# 	print(node.nodeID, idx)
		# 	print('FIP for each slp system')
		# 	print(node.FIP)
		# 	print('Stress at max tension')
		# 	print(node.stress[43])
		# 	print('Max plastic strain')
		# 	print(node.muMax)
		# 	print('Max normal stress for each slip system')
		# 	print(node.stressNormalMax)
		# 	print('Shear strain range for each slip system')
		# 	print(node.gammaRange)
			# print(node.muMin)

		# if node.nodeID in [4406, 4405, 4379, 4384, 4453]:
		# # if np.linalg.norm(node.coord[1] - 0.6) < 1e-5:
		# 	print(node.nodeID, idx)
		# 	# print(np.argmax(np.array([stress for stress in node.stress])[:, 2]))
		# 	# print(np.array([stress for stress in node.stress])[-1])
		# 	# print(node.n)
		# 	print(FIP)
		# 	# print(idx)
		# 	print(direction)
		# 	print('***************')

		# if sameSide(vecInwards, direction):
		# 	direction = -direction


		direction = np.zeros(3)
		for i in range(len(FIP)):
			if sameSide(vecInwards, node.s[:, i]):
				direction += abs(FIP[i]) * -node.s[:, i]
			else:
				direction += abs(FIP[i]) * node.s[:, i]

		direction = direction / np.linalg.norm(direction)

		directions.append(direction)

		# print(node.nodeID)
		# print(FIP)
		# print(np.transpose(np.array(node.s)))
		# print('direction is:', direction)
	return np.array(directions)


def findByCoord(arr, target, tolerance=1e-5):
    """
    Finds the index of a 1x3 NumPy array within a nx3 NumPy array with some tolerance.

    Parameters:
        arr (numpy.ndarray): The nx3 NumPy array to search.
        target (numpy.ndarray): The 1x3 NumPy array to find.
        tolerance (float): The maximum allowed difference between the values of the arrays.

    Returns:
        The index of the first occurrence of the target array in the arr array with tolerance.
        If the target is not found within the tolerance, returns None.
    """
    diff = np.abs(arr - target)
    sum_diff = np.sum(diff, axis=1)
    indices = np.where(sum_diff <= tolerance)[0]
    if len(indices) > 0:
        return indices[0]
    else:
        return None



def sameSide(vector1, vector2):
	# Calculate the dot product of the vectors
	dot_product = np.dot(vector1, vector2)

	return dot_product > 0

	# Calculate the magnitudes of the vectors
	# mag1 = np.linalg.norm(vector1)
	# mag2 = np.linalg.norm(vector2)

	# # Calculate the angle between the vectors in radians
	# angle = np.arccos(dot_product / (mag1 * mag2))

	# return angle < np.pi/2

def getDistance(frontNode, nCycle=1):
	distances = []
	for node in frontNode:
		distances.append(node.dadN * nCycle)
	return np.array(distances)


def writeDisp(nodeLables, distances, directions, fileName):
	disps = []
	for inode in range(len(nodeLables)):
		disp = np.zeros(4)
		disp[0] = nodeLables[inode]
		disp[1:] = distances[inode] * directions[inode, :]
		disps.append(disp)
	np.savetxt(fileName, np.array(disps))
		

# Define a front node class to store all information
class FrontNode:

	def __init__(self, nodeID):
		# Node ID
		self.nodeID = nodeID
		# Grains that contain this node
		self.inGrain = None
		# Max and Min plastic strain
		self.muMax = None
		self.muMin = None
		# Stress
		self.stress = []
		# Node coordinate
		self.coord = None
		# Slip systems
		self.s = None
		self.n = None
		# \Delta\gamma^{\alpha}
		self.gammaRange = None
		# \sigma_n^{\alpha}
		self.stressNormalMax = None
		# FIP
		self.FIP = None
		# \Delta CTD
		self.deltaCTD = None
		# Crack growth rate
		self.dadN = None
#----------------------------------------------------------------------other utility functions------------------------------------------------------------------



#-------------------------------------------------------------------------main function-------------------------------------------------------------------------
if __name__ == '__main__':
    start_time = time.time()

    reRun = True

    if reRun:
        # Open odb file to extract data
        odbFile = './tension_linear_hybrid.odb'
        odb = openOdb(odbFile)

        frontSet = odb.rootAssembly.nodeSets['FRONT']

        # Compute FIP for each front node
        print('Computing FIP ...')
        frontSetWInfo = computeFIP(odb, frontSet)

        # Compute da/dN for each front node
        deltaCTD, dadN = computedadN(odb, frontSet)

        # Assign \Delta CTD and da/dN to the front node object
        FrontNodePosition = np.loadtxt('./frontNodeCoord.txt')
        for i, frontNode in enumerate(frontSetWInfo):
            idx = findByCoord(FrontNodePosition, frontNode.coord)
            frontNode.deltaCTD = deltaCTD[idx]
            frontNode.dadN = dadN[idx]

        # Save the frontnode to file
        saveObject(frontSetWInfo, 'frontNode.pkl')

    else:
        frontSetWInfo = loadObject('frontNode.pkl')

    # Writing node_deltaCTD.txt
    with open("node_deltaCTD.txt", "w") as f:
        for node in frontSetWInfo:
            line = np.concatenate((node.coord, [node.deltaCTD]), axis=0)
            f.write('%f, %f, %f, %f\n' % (line[0], line[1], line[2], line[3]))

    # Writing da/dN to file
    filename = './dadN.txt'
    with open(filename, 'w') as file:
        for node in frontSetWInfo:
            file.write(str(node.dadN) + '\n')

    # Other operations...
    directions = getDirection(frontSetWInfo)
    distances = getDistance(frontSetWInfo, nCycle=1)

    coord = np.array([node.coord for node in frontSetWInfo])
    distances = np.expand_dims(distances, axis=1)
    distances = smoothen_stress_arc_length_slow(distances, coord, std=0.04)

    # Writing displacement to file
    nodeLables = [node.nodeID for node in frontSetWInfo]
    fileName = './disp.dat'
    writeDisp(nodeLables, distances, directions, fileName)

    # Writing max s33 to file
    with open('maxSSmooth.txt', 'w') as file:
        for node in frontSetWInfo:
            line = np.concatenate((node.coord, node.stress[18]), axis=0)
            file.write('%f, %f, %f, %f, %f, %f, %f, %f, %f\n' % (line[0], line[1], line[2], line[3], line[4], line[5], line[6], line[7], line[8]))

    # Writing directions to file
    with open('directions.txt', 'w') as file:
        for i, node in enumerate(frontSetWInfo):
            line = np.concatenate((node.coord, directions[i, :]), axis=0)
            file.write('%f, %f, %f, %f, %f, %f\n' % (line[0], line[1], line[2], line[3], line[4], line[5]))

    # Summarize total run time
    total_run_time = time.time() - start_time
    print("Total postprocessing execution time: {:.2f} seconds".format(total_run_time))



		


#-------------------------------------------------------------------------main function-------------------------------------------------------------------------
		




