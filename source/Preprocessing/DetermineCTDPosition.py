'''
This program determine the position of the point "behind" each crack front node
'''
 
import numpy as np
# import matplotlib.pyplot as plt
from scipy.interpolate import splprep, splev, CubicSpline
from scipy.optimize import root, minimize, LinearConstraint
import trimesh
import scipy.interpolate as spi
import scipy.optimize as spopt
import copy
from scipy.interpolate import BSpline
from scipy.integrate import quad
from scipy.integrate import cumtrapz

from util import * # Note that this script is modified, and is different from previous versions (i.e., for paper3)
import os
import sys

def loadCrack(MicroInput):
	# Creat a util object
	u = util()
	# Load mesh from microinput file. 
	# nodes, elecon, _, frontNode = u.read_microinput(MicroInput)
	nodes, lip, elecon, frontNode = u.read_geof(MicroInput)
	# correct the nodal positions as they are adjusted in abaqus
	# print('Nodal positions are adjusted based on Abaqus')
	# node_adjust = np.loadtxt('./nodal_coordinates.txt', delimiter=',')
	# nodes[:, 1:] = node_adjust[0:len(nodes), 1:]
	# Reconstruct vertices and faces for pyvista 
	vertices = nodes[lip-1, 1:]
	faces = elecon.astype(int)
	# Create mesh as trimesh object
	crack = trimesh.Trimesh(vertices=vertices, faces=faces)
	# fig = plt.figure()
	# ax = fig.add_subplot(projection='3d')
	# plot4Trimesh(crack, ax)
	# crack = o3d.geometry.TriangleMesh()
	# crack.vertices = o3d.utility.Vector3dVector(vertices)
	# crack.triangles = o3d.utility.Vector3iVector(faces)
	# Position of all front nodes
	positions = nodes[frontNode-1, 1:]
	# Round to avoid tiny difference
	positions = np.round(positions, 12)
	# Only keep the unique points
	positions = np.unique(positions, axis=0)
	# Reorder front node positions
	positions = ccwOrder3D(positions)
	# Export the positions of the rearranged front node
	np.savetxt('frontNodeCoord.txt', positions)
	# Compute tagent directions for each node on the crack front and use them as normal to the circle mesh (use spline)
	derv = evaluateDerivatives(positions)
	normals = derv
	# Visulization of tagent vectors
	if False:
		fig = plt.figure()
		ax = fig.add_subplot(111, projection='3d')
		# ax.plot3D(positions[:, 0], positions[:, 1], positions[:, 2])
		ax.scatter(positions[:, 0], positions[:, 1], positions[:, 2], c = 'r', marker='o')
		ax.quiver(positions[:, 0], positions[:, 1], positions[:, 2], derv[:, 0], derv[:, 1], derv[:, 2], length=0.015, normalize=True)
		ax.set_xlabel('X-axis')
		ax.set_ylabel('Y-axis')
		ax.set_zlabel('Z-axis')
		ax.set_zlim(0.0, 0.3)
		plt.show()
	return normals, positions, crack, vertices


def evaluateDerivatives(positions):
	tck, u = splprep(positions.T, s=0, k=3)
	x, y, z= splev(u, tck, der=1)
	# Tagent vector
	derv = np.transpose(np.array([x, y, z]))
	for i in range(derv.shape[0]):
		derv[i,:] = derv[i,:]/np.linalg.norm(derv, axis=1)[i]
	return derv


def evaluateTagent(positions):
	positionLoop = np.concatenate([positions[-1:], positions, positions[:1]])
	tagents = []
	for i in range(1, len(positionLoop)-1):
		tagent1 = positionLoop[i, :] - positionLoop[i-1, :]
		tagent2 = positionLoop[i+1, :] - positionLoop[i, :]
		tagent = tagent1 + tagent2
		tagent = tagent/np.linalg.norm(tagent)
		tagents.append(tagent)
	return np.array(tagents)


def ccwOrder3D(points, centroid=None):
    n = len(points)
    if (centroid is None):
        centroid = np.mean(points, axis=0)
    points_centered = points - centroid
    angles = np.arctan2(points_centered[:, 1], points_centered[:, 0])
    ccw_indexes = np.argsort(angles)
    return points[ccw_indexes]

def ccwOrderRefPlane(points):
    origin = np.mean(points, axis=0)
    norm = np.array([0, 0, 1])
    v = points - origin
    angles = np.arctan2(np.linalg.norm(np.cross(v, norm), axis=1), np.dot(v, norm))
    return points[np.argsort(angles)]


# A circle mesh centered at the front node and pointed to the normal direction with specific radius
def constructCircleMesh(center, radius, normal):

	# Create a point cloud within a circle
	# Reference: https://math.stackexchange.com/questions/73237/parametric-equation-of-a-circle-in-3d-space
	# (1) Find two unit vectors that are perdicular to the normal and to each other
	a = perpendicularVector(normal)
	b = np.cross(a, normal)

	# (2) Sample points on the circile with different radius (parameterized by a, b and c)
	sample = []
	for r in func(np.linspace(0, radius, num=20)):
		for theta in np.linspace(0, 2*np.pi, num=50):
			x, y, z = sampleFromCircle(a, b, center, r, theta)
			sample.append(np.array([x, y, z]))
	sample = np.array(sample)

	circleEdge = []
	for theta in np.linspace(0, 2*np.pi, num=200):
		x, y, z = sampleFromCircle(a, b, center, radius, theta)
		circleEdge.append(np.array([x, y, z]))
	circleEdge = np.array(circleEdge)

	'''
	# Visualize the points
	# if False:
	# 	fig = plt.figure()
	# 	ax = fig.add_subplot(111, projection='3d')
	# 	ax.scatter(sample[:, 0], sample[:, 1], sample[:, 2], c = 'r', marker='o')
	# 	ax.set_xlabel('X-axis')
	# 	ax.set_ylabel('Y-axis')
	# 	ax.set_zlabel('Z-axis')
	# 	plt.show()

	# (3) Construct mesh from the point cloud
	cloud = pv.PolyData(sample)
	surf = cloud.delaunay_2d()
	vertices = surf.points
	faces = []
	for i in range(int(len(surf.faces)/4)):
		faces.append(surf.faces[i*4+1 : (i+1)*4])
	faces = np.array(faces)
	# Convert to trimesh format
	surf = trimesh.Trimesh(vertices=vertices, faces=faces)
	# surf = o3d.geometry.TriangleMesh()
	# surf.vertices = o3d.utility.Vector3dVector(vertices)
	# surf.triangles = o3d.utility.Vector3iVector(faces)
	# Visualize the mesh
	if False:
		o3d.visualization.draw_geometries([surf])
	'''
	return circleEdge


def perpendicularVector(v):
	x = np.random.randn(3)  # take a random vector
	x -= x.dot(v) * v       # make it orthogonal to k
	x /= np.linalg.norm(x)
	return x


def sampleFromCircle(a, b, c, r, theta):
	x = c[0] + r * np.cos(theta) * a[0] + r * np.sin(theta) * b[0]
	y = c[1] + r * np.cos(theta) * a[1] + r * np.sin(theta) * b[1]
	z = c[2] + r * np.cos(theta) * a[2] + r * np.sin(theta) * b[2]
	return x, y, z


def func(x):
	return x**3


def findCTDPosition(crack, normals, positions, radius, vertices, show=True, augment=True):
	intersectPts = []
	# Loop over each crack front
	for i in range(normals.shape[0]):
		center = positions[i, :]
		normal = normals[i, :]
		circleEdge = constructCircleMesh(center, radius, normal)
		# Visualize the mesh
		if False:
			fig = plt.figure()
			ax = fig.add_subplot(projection='3d')
			plot4Trimesh(crack, ax)
			ax.scatter(circleEdge[:, 0], circleEdge[:, 1], circleEdge[:, 2], s=5, c = 'b', marker='o')
			ax.scatter(positions[:, 0], positions[:, 1], positions[:, 2], s=5, c = 'r', marker='o')
			ax.set_xlabel('X-axis')
			ax.set_ylabel('Y-axis')
			ax.set_zlabel('Z-axis')
			#plot4Trimesh(circleEdge, ax)
			# ax.set_xlim(0.25, 0.75)
			# ax.set_ylim(0.25, 0.75)
			# ax.set_zlim(0.25, 0.75)
			plt.show()
		# Intersection between circle and crack
		# intersection = trimesh.boolean.intersection([circle, crack])
		intersection = trimesh.intersections.mesh_plane(crack, normal, center)
		intersection = round_list_of_lists(intersection)
		intersection = segments_to_matrix(intersection, center, debug=False)
		
			
		if False:
			# intersection = trimesh.intersections.mesh_plane(crack, normal, center)
			fig = plt.figure()
			ax = fig.add_subplot(111, projection='3d')
			for line in intersection:
				ax.scatter(line[:, 0], line[:, 1], line[:, 2], c = 'r', marker='o')
			# ax.plot(intersection[:, 0], intersection[:, 1], intersection[:, 2], c = 'gray', marker='o', markersize=2)
			# ax.scatter(circleEdge[:, 0], circleEdge[:, 1], circleEdge[:, 2], s=5, c = 'r', marker='o')
			ax.scatter(center[0], center[1], center[2], s=20, c = 'k', marker='o')
			# plot4Trimesh(crack, ax, alpha=0.7)
			ax.set_xlabel('X-axis')
			ax.set_ylabel('Y-axis')
			ax.set_zlabel('Z-axis')
			plt.show()
		# intersection = distanceOrder(intersection, refPoint=center)
		intersectPt = recursiveFind(center, intersection, radius=radius, tol=1e-8)
		# Check if the intersetion point is radius away from the center
		if np.abs(np.linalg.norm(intersectPt - center) - radius) > 1e-6:
			# Throw a warning and print the point and radius
			# print a separator	
			print('---------------------------------------------')
			print('Warning: The intersection point is not %f away from the center!' %radius)
			print('The front node is: ', center)
			print('The intersection point is: ', intersectPt)
			print('The radius is: ', radius)
			print('---------------------------------------------')


		# intersectPt = findLenOnSpline(intersection, center, length=radius)
		intersectPts.append(intersectPt)


		'''
		# Find the intersection point by spline intersection
		splineIntersection = CubicSpline(np.linspace(0, 1, len(intersection)), intersection)
		splineCircle = CubicSpline(np.linspace(0, 1, len(circleEdge)), circleEdge)
		# Data augmentation for the intersection line
		if augment:
			intersectionAugmented = splineIntersection(np.linspace(0, 1, len(intersection)*5))
			splineIntersectionAugmented = CubicSpline(np.linspace(0, 1, len(intersectionAugmented)), intersectionAugmented)
			intersection = intersectionAugmented
			splineIntersection = splineIntersectionAugmented
		#try:
		intersectPt, intersectPtOnCircle, flag = findIntersection(splineIntersection, splineCircle)
		# except:
		# 	return np.array(intersectPts)
		if not flag:
			print('At node %d, the intersection point is not found' % i)
		intersectPts.append(intersectPt)
		'''
		if False:
			fig = plt.figure()
			ax = fig.add_subplot(111, projection='3d')
			ax.plot(intersection[:, 0], intersection[:, 1], intersection[:, 2], c = 'gray', marker='o', markersize=2)
			# ax.scatter(circleEdge[:, 0], circleEdge[:, 1], circleEdge[:, 2], s=2, c = 'gray', marker='o')
			ax.scatter(circleEdge[:, 0], circleEdge[:, 1], circleEdge[:, 2], s=5, c = 'b', marker='o')
			ax.scatter(center[0], center[1], center[2], s=20, c = 'b', marker='o')
			ax.scatter(intersectPt[0], intersectPt[1], intersectPt[2], s=20, c = 'r', marker='o')
			ax.set_xlabel('X-axis')
			ax.set_ylabel('Y-axis')
			ax.set_zlabel('Z-axis')
			plt.show()
	return np.array(intersectPts)

def round_list_of_lists(lst):
    for i in range(len(lst)):
        for j in range(len(lst[i])):
            lst[i][j] = np.round(lst[i][j], 12)
    return lst


def segments_to_matrix(segments, center, debug=True):
    # Check whether center is in the list of segments
    if point_not_in_list_of_lists(center, segments):
        # Throw a warning
        print('---------------------------------------------')
        print('Warning: The center (%f, %f, %f) is not found in the intersection line, manually added!' %(center[0], center[1], center[2]))
        print('It might be caused by the element quality!')
        print('---------------------------------------------')
        # find the closest point to center in the list of segments
        closet_point = find_closest_point(center, segments)
        # Add the segment between center and closet_point to the segments numpy array
        segments = np.append(segments, np.array([[center, closet_point]]), axis=0)
    # Find the first point in the line
    point = center
    matrix = [point]
    # Iterate over the line segments to find the rest of the points
    while True:
        found_next_point = False
        for segment in segments:
            if all(segment[0] == point) and not_in_list_of_lists(segment[1], matrix):
                point = segment[1]
                matrix.append(point)
                found_next_point = True
                break
            elif all(segment[1] == point) and not_in_list_of_lists(segment[0], matrix):
                point = segment[0]
                matrix.append(point)
                found_next_point = True
                break
        
        # If we couldn't find the next point, we're done
        if not found_next_point:
            break
    # if debug:
    # 	print(segments)
    # Convert the list of points into a matrix
    matrix = np.array(matrix)
    
    return matrix


def find_closest_point(point, segments):
	# Find the closest point in the list of segments
	closest_point = None
	min_distance = 1e10
	for segment in segments:
		for pt in segment:
			distance = np.linalg.norm(pt - point)
			if distance < min_distance:
				min_distance = distance
				closest_point = pt
	return closest_point

def not_in_list_of_lists(num_list, list_of_lists):
    for sub_list in list_of_lists:
        if all(num_list == sub_list):
            return False
    return True

def point_not_in_list_of_lists(point, list_of_lists):
	for sub_list in list_of_lists:
		for pt in sub_list:
			if all(pt == point):
				return False
	return True

def find_first_point(intersection):
	# Condensed the intersection array by one dim
	intersectionTemp = []
	for j in range(intersection.shape[0]):
		if j == 0:
			intersectionTemp = intersection[j,:,:]
		else:
			intersectionTemp = np.concatenate((intersectionTemp, intersection[j,:,:]), axis=0)
	a = intersectionTemp
	a = a[a[:, 0].argsort()]
	return a[0]


def distanceOrder(line, refPoint):
	distances = np.linalg.norm(line - refPoint, axis=1)
	# Rearrange the array based on the distances
	line = line[np.argsort(distances)]
	return line


def recursiveFind(center, line, radius=0.01, tol=1e-8):
	# Reverse points if the order is wrong
	if np.linalg.norm(line[0, :] - center) > np.linalg.norm(line[-1, :] - center):
		line = np.flip(line, axis=0)
	# If center not in line, manually add
	if not is_array_in_ndarray(np.round(center, 12), line):
		line = np.concatenate((center[np.newaxis, :], line), axis=0)
		print('center added to the intersection line')
		print(center)
	distance = np.inf
	count = 0
	while (distance - radius) > tol:
		count += 1
		if np.remainder(count, 1000) == 0:
			print('1000 iterations are executed')
		currPoint = line[0, :]
		lastPoint = currPoint
		distanceLast = np.linalg.norm(lastPoint - center)
		for i in range(1, len(line)):
			currPoint = line[i, :]
			distance = np.linalg.norm(currPoint - center)
			if ((distance >= radius) and (distanceLast < radius)) or ((distance <= radius) and (distanceLast > radius)):
				break
			else:
				distanceLast = distance
				lastPoint = currPoint
		# Define spline and re-sample points between currPoint and lastPoint
		Spline = CubicSpline(np.linspace(0, 1, 2), np.concatenate(([lastPoint], [currPoint]), axis=0))
		line = Spline(np.linspace(0, 1, 20))
	return currPoint


def is_array_in_ndarray(arr, ndarray):
    for i in range(len(ndarray)):
        if np.array_equal(arr, ndarray[i]):
            return True
    return False

def findLenOnSpline(points, initialPt, length=0.01):
	# Reverse points if the order is wrong
    if np.linalg.norm(points[0, :] - initialPt) > 1e-8:
        points = np.flip(points, axis=0)
	# Compute the length of the spline
    distances = np.sqrt(np.sum(np.diff(points, axis=0)**2, axis=1))
    cumulative_distances = np.cumsum(distances)
    total_length = cumulative_distances[-1]
    if total_length < length:
    	raise ValueError("The query length %f is greater than the crack size %f" %(length, total_length))
    # Find the index of the point that is "length" away from the beginning
    index = np.searchsorted(cumulative_distances, length)
    # Compute the fraction of the distance between the two adjacent points
    # that the desired point lies on
    remaining_length = length - cumulative_distances[index-1]
    segment_length = distances[index]
    fraction = remaining_length / segment_length
    # Compute the coordinates of the desired point using linear interpolation
    p0, p1 = points[index:index+2]
    point_on_spline = p0 + fraction * (p1 - p0)

    return point_on_spline


def bspline(t, c, k, tck):
    return np.array(BSpline(tck[0], c.T, k)(t)).T


def bspline_length(t, c, k, tck):
    x = np.array([bspline(u, c, k, tck) for u in np.linspace(0, t, num=100)])
    length, _ = quad(lambda u: np.linalg.norm(np.gradient([bspline(v, c, k, tck) for v in np.linspace(0, u, num=100)]), axis=1), 0, t)
    return length


def find_point_on_bspline(length, c, k, t, tck):
    # Calculate the total length of the B-spline curve
    total_length, _ = quad(lambda u: np.linalg.norm(np.gradient([bspline(v, c, k, tck) for v in np.linspace(0, u, num=100)]), axis=1), 0, t)

    # Define a function that computes the difference between the desired length and the actual length
    def objective_function(u):
        return bspline_length(u, c, k, tck) - length

    # Use binary search to find the value of t that corresponds to the desired length
    epsilon = 1e-8
    t_min = 0.0
    t_max = t
    while (t_max - t_min) > epsilon:
        t_mid = (t_min + t_max) / 2
        if objective_function(t_mid) < 0:
            t_min = t_mid
        else:
            t_max = t_mid

    # Evaluate the B-spline at the parameter value that corresponds to the desired length
    return bspline(t_min, c, k, tck)


def plot4Trimesh(trim, ax, alpha=1):
	ax.plot_trisurf(trim.vertices[:, 0], trim.vertices[:,1], trim.vertices[:,2], triangles=trim.faces, alpha=alpha);


def findIntersection(spline1, spline2):
    def objective(t):
        x1 = spline1(t[0])
        x2 = spline2(t[1])
        return np.linalg.norm(x1-x2)
    
    # Define the constraints
    cons = [{'type': 'ineq', 'fun': lambda a:  a[0]},
            {'type': 'ineq', 'fun': lambda a:  a[1]},
            {'type': 'ineq', 'fun': lambda a: -a[0] + 1},
            {'type': 'ineq', 'fun': lambda a: -a[1] + 1}]
    # To resolve the instability of the solver, resolve until objective function is minized
    x = np.array([0., 0.])
    tol = 1e-8
    count = 0
    flag = True
    while objective(x) > tol:
        if count < 500:
            flag = True
            count += 1
            xinit = np.random.rand(2)
            res = minimize(objective, xinit, constraints=cons, method='COBYLA', tol=tol)
            x = res.x
        elif count > 1000:
            flag = False
            return spline1(res.x[0]), spline2(res.x[1]), flag
        else:
            flag = True
            count += 1
            xinit = np.random.rand(2)
            res = minimize(objective, xinit, constraints=cons, method='trust-constr', tol=tol)
            x = res.x
    return spline1(res.x[0]), spline2(res.x[1]), flag


def findIntersection2(spline1, spline2):
    # Define a function that returns the difference between two spline values
    def spline_difference(x):
        y1 = np.array(spi.splev(x, spline1))
        y2 = np.array(spi.splev(x, spline2))
        return np.linalg.norm(y1 - y2)
    # Find the roots of the spline difference function
    root = spopt.root(spline_difference, x0=0.5, method='hybr', tol=1e-200).x
    # Interpolate the spline values at the roots
    x = spi.splev(root, spline1)
    y = spi.splev(root, spline2)
    return np.array(x), np.array(y)


if __name__ == '__main__':
    
	# # Ask the user to enter the filename
	# filename= input("Enter the filename (without quotes): ")
	# # Ask the user to enter the filepath
	# work_dir= input("Enter the working directory (without quotes): ")  

	# Get filename and work_dir from arguments
	filename = sys.argv[1]
	work_dir = sys.argv[2] 
	# If work dir is not ended with a slash, add a slash
	if work_dir[-1] != '/':
		work_dir += '/' 
	os.chdir(work_dir)

	MicroInput = filename
	normals, positions, crack, vertices = loadCrack(MicroInput)
	radius = 0.001
	# Find the intersection points. augment is the flag to indicate whether perform data augmentation for the intersection line
	intersectPts = findCTDPosition(crack, normals, positions, radius, vertices)
	# Write to file
	np.savetxt('intersectPts.txt', intersectPts)
	# print(intersectPts)
	# visulization
	if False:
		fig = plt.figure()
		ax = fig.add_subplot(111, projection='3d')
		ax.scatter(positions[:, 0], positions[:, 1], positions[:, 2], c = 'r', marker='o')
		ax.scatter(intersectPts[:, 0], intersectPts[:, 1], intersectPts[:, 2], c = 'b', marker='o')
		ax.set_xlabel('X-axis')
		ax.set_ylabel('Y-axis')
		ax.set_zlabel('Z-axis')
		#ax.set_zlim(-0.01,0.01)
		plt.show()


