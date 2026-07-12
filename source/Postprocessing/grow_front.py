# Script to growing crack front based on displacement  of every point on the front
# Copyrights: Damin Xia

import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
import math
from scipy.spatial import Delaunay
import pyvista as pv
# import open3d as o3d


#=============
class grower:
#=============

	def __init__(self, mesh_inp, disp_inp = None, is_test = True):
		# input mesh which contains the position of crack fronts
		self.mesh_inp = mesh_inp
		# input displacement for every point on the front
		self.disp_inp = disp_inp
		# if it is a test, the displacement will be generated randomly
		self.is_test = is_test

	''' This is to read abaqus input file
	def read_front(self):
		file = open(self.mesh_inp, 'r')
		# read unitl node table is reached
		tline = file.readline()
		while '*NODE' not in str.upper(tline):
			tline = file.readline()
		# read in nodal table
		nodes = []
		tline = file.readline()
		nodes.append(np.fromstring(tline, dtype = np.float64, sep = ','))
		while '*' not in str.upper(tline):
			tline = file.readline()
			nodes.append(np.fromstring(tline, dtype = np.float64, sep = ','))
		nodes.pop(-1)
		# read until front node set is reached
		while '*NSET,NSET=FRONT' not in str.upper(tline):
			tline = file.readline()
		# read in front nodes
		front_nodes = np.empty((0), int)
		tline = file.readline()
		front_nodes = np.append(front_nodes, np.fromstring(tline, dtype = int, sep = ','), axis = 0)
		while '*' not in str.upper(tline):
			tline = file.readline()
			front_nodes = np.append(front_nodes, np.fromstring(tline, dtype = int, sep = ','), axis = 0)
		# create fribt nodal table
		front_ndtb = []
		all_nodes = np.array([x[0] for x in nodes]).astype(int)
		for inode in front_nodes:
			mask = np.isin(all_nodes, inode)
			idx = int(np.nonzero(mask)[0])
			front_ndtb.append(nodes[idx][:])
		return front_ndtb
	'''

	def read_crack(self):
		file = open(self.mesh_inp, 'r')

		# read unitl node table is reached
		tline = file.readline()
		while '**NODE' not in str.upper(tline):
			tline = file.readline()
		# read number of nodes and dimension
		tline = file.readline()
		nnode, dim = np.fromstring(tline, dtype = int, sep = ' ')
		# read in nodal table
		nodes = np.zeros((nnode, dim + 1))
		tline = file.readline()
		count = 0
		while '*' not in str.upper(tline):
			tline = file.readline()
			try:
				nodes[count][:] = np.fromstring(tline, dtype = np.float64, sep = ' ')
				count += 1
			# this is when '*' is reached
			except:
				break

		# read unitl front is reached
		# while '**elset sides0' not in str.lower(tline):
		# 	tline = file.readline()
		# # read in crack front
		# sides0Ele = np.empty((0), int)
		# tline = file.readline()
		# sides0Ele = np.append(sides0Ele, np.fromstring(tline, dtype = int, sep = ' '), axis = 0)
		# while '*' not in str.upper(tline):
		# 	tline = file.readline()
		# 	sides0Ele = np.append(sides0Ele, np.fromstring(tline, dtype = int, sep = ' '), axis = 0)
		# print(sides0Ele)

		
		# read unitl front is reached
		while '**NSET FRONT' not in str.upper(tline):
			tline = file.readline()
		# read in crack front
		front = np.empty((0), int)
		tline = file.readline()
		front = np.append(front, np.fromstring(tline, dtype = int, sep = ' '), axis = 0)
		while '*' not in str.upper(tline):
			tline = file.readline()
			front = np.append(front, np.fromstring(tline, dtype = int, sep = ' '), axis = 0)

		# create frobt nodal table
		front_ndtb = []
		all_nodes = np.array([x[0] for x in nodes]).astype(int)
		for inode in front:
			mask = np.isin(all_nodes, inode)
			idx = int(np.nonzero(mask)[0])
			front_ndtb.append(nodes[idx][:])

		# read until '**nset lip' is reached
		while '**NSET LIP' not in str.upper(tline):
			tline = file.readline()
		# read in crack surface nodes
		lip = np.empty((0), int)
		tline = file.readline()
		lip = np.append(lip, np.fromstring(tline, dtype = int, sep = ' '), axis = 0)
		while '*' not in str.upper(tline):
			tline = file.readline()
			lip = np.append(lip, np.fromstring(tline, dtype = int, sep = ' '), axis = 0)

		# create lip nodal table
		# lip_ndtb = []
		# all_nodes = np.array([x[0] for x in nodes]).astype(int)
		# for inode in lip:
		# 	mask = np.isin(all_nodes, inode)
		# 	idx = int(np.nonzero(mask)[0])
		# 	lip_ndtb.append(nodes[idx][:])
		# read unitl '**faset Nlip' is reached
		while '**FASET SIDE0' not in str.upper(tline):
			tline = file.readline()
		# read in elecon for crack surface mesh
		lip_elecon = np.empty((0), int)
		tline = file.readline()
		lip_elecon = np.append(lip_elecon, np.fromstring(tline[2:], dtype = int, sep = ' '), axis = 0)
		while '*' not in str.upper(tline):
			tline = file.readline()
			lip_elecon = np.append(lip_elecon, np.fromstring(tline[2:], dtype = int, sep = ' '), axis = 0)
		lip_elecon = np.reshape(lip_elecon, (int((len(lip_elecon)/3)), 3))

		# read unitl '**liset FRONT0' is reached
		while '**LISET FRONT0' not in str.upper(tline):
			tline = file.readline()
		# read in crack front line table
		lines = []
		tline = file.readline()
		lines.append(np.fromstring(tline[5:], dtype = int, sep = ' '))
		while '*' not in str.upper(tline):
			tline = file.readline()
			lines.append(np.fromstring(tline[5:], dtype = int, sep = ' '))
		lines.pop(-1); lines.pop(-1)
		# renumber lip nodal table and elecon such that they starts from 1
		# note that due to the OOP nature of python, all associated node numbering starting from nodes are changed (including front)
		
		# Throw a warning to warn user that there may be elements missing in the lip_elecon
		print('------------------------------------------------------------------------')
		print('Warning: crack surface is read from geof file, there may be missing elements')
		print('         Fix this in function read_geof() in file grow_front.py')
		print('------------------------------------------------------------------------')
		# create lip nodal table from lip_elecon
		nodes = np.array(nodes)
		lip_ndtb = np.unique(np.array(lip_elecon))
		positions = np.where(np.isin(nodes[:, 0], lip_ndtb))[0]
		lip_ndtb = nodes[positions, :]

		return front_ndtb, lip_ndtb, lip_elecon, lines

	# renumber lip nodal table and elecon such that they starts from 1
	def renumber(self, lip_ndtb, lip_elecon):
		mapping = np.arange(1, len(lip_ndtb) + 1)
		lip_nodes = [x[0] for x in lip_ndtb]
		# renumber elecon
		for i in range(np.size(lip_elecon, 0)):
			for j in range(np.size(lip_elecon, 1)):
				mask = np.isin(lip_nodes, lip_elecon[i][j])
				idx = np.nonzero(mask)[0]
				idx = idx.astype(int)
				try:
					lip_elecon[i][j] = mapping[idx]
				except:
					print('idx is', mapping[idx])
		# renumber nodal table
		for i in range(len(lip_nodes)):
			lip_ndtb[i][0] = mapping[i]

	def add_disp_from_file(self):
		print("Read disp from file!")
		# read displacement from file
		file = open(self.disp_inp, 'r')
		# read till the end
		disp = []
		lines = file.readlines()
		for line in lines:
			disp.append(np.fromstring(line, dtype = np.float64, sep = ' '))
		# read front nodal table from file
		front, _, _, _= self.read_crack()
		# sort the two tables based on nodal number
		front.sort(key = lambda x: x[0])
		disp.sort(key = lambda x: x[0])

		# add a check
		# if [x[0] for x in front] != [x[0] for x in disp]:
		# 	raise Exception("The one to one mapping of the node numbering between front table and displacement table does not exist, please check either (or both) files to makes sure it is correct")
		# add the displacement to the front nodal table
		for i in range(len(front)):
			front[i][1:] = front[i][1:] + disp[i][1:]
		return front

	def add_disp_auto(self):
		print("For testing only!\n")
		# read front nodal table from file
		front, _, _, _ = self.read_crack()
		# sort front based on nodal number
		front.sort(key = lambda x: x[0])
		# first find the center of the geometry
		x = [x[1] for x in front]
		y = [x[2] for x in front]
		z = [x[3] for x in front]
		center = [np.mean(x), np.mean(y), np.mean(z)]
		# loop over each front point, create vector bewtween each point and center, extend along that vector for random distance
		np.random.seed(0)
		z_disp = np.linspace(-0.03, 0.03, num=len(front))
		# for i in range(len(front)):
		# 	vec = front[i][1:] - center
		# 	front[i][1:] += vec * 0.2#np.random.rad(1)
		# 	#front[i][1] += math.sin(math.radians(front[i][1]*10))*0.1
		# 	#front[i][1] += (math.sin(math.radians(i)) + 1) * 0.05
		# 	#front[i][2] += (math.sin(math.radians(i)) + 1) * 0.05
		# 	# add some pertubation in the z direction
		# 	front[i][3] += (math.sin(math.radians(front[i][1]))*100-0.9) * 0.1
		#front[:][3] = np.linspace()
		return front

	def grow(self):
		# not a test, read disp from the table
		if (self.is_test == False):
			front = self.add_disp_from_file()
		# is a test, generate displacement randomly
		else:
			front =  self.add_disp_auto()
		# read lip nodal table and elecon --> this can be merged with add disp
		_, lip_ndtb, lip_elecon, _ = self.read_crack()
		# sort lip based on nodal number
		lip_ndtb.sort(key = lambda x: x[0])
		# modify the crack nodal table
		front_nodes = [x[0] for x in front]
		lip_nodes = [x[0] for x in lip_ndtb]
		mask = np.isin(lip_nodes, front_nodes)
		idx = np.nonzero(mask)[0]
		idx = idx.astype(int)
		for i in range(len(idx)):
			# add a check 
			if lip_ndtb[idx[i]][0] != front[i][0]:
				raise Exception("node numbering in the lip table and front table is not one to one mapping")
			lip_ndtb[idx[i]][:] = front[i][:]
		return lip_ndtb, lip_elecon

	def extend(self):
		'''
		In contrast with function 'grow', which directly moves the front nodes, this function add a layer 
		of element such that the original crack fronts are preserved
		'''
		# not a test, read disp from the table
		if (self.is_test == False):
			front= self.add_disp_from_file()
		# is a test, generate displacement randomly
		else:
			front =  self.add_disp_auto()
		# read old front, lip nodal table and elecon
		front_old, lip_ndtb, lip_elecon, lines_old = self.read_crack()
		# renumber front
		for i in range(len(front)):
			front[i][0] = lip_ndtb[-1][0] + i + 1
		# contruct new front lines
		lines = np.zeros((len(lines_old), len(lines_old[0])))
		lines_old1 = [x[0] for x in lines_old]; lines_old2 = [x[1] for x in lines_old]
		front_old_nodes = [x[0] for x in front_old]
		for i in range(len(lines_old)):
			idx1 = np.where(front_old_nodes == lines_old1[i])[0]
			idx2 = np.where(front_old_nodes == lines_old2[i])[0]
			lines[i][0] = front[int(idx1)][0]
			lines[i][1] = front[int(idx2)][0]
		# construct new elements
		front_elecon = np.zeros((len(lines) * 2, 3))
		for i in range(len(lines)):
			front_elecon[2 * i][0] = lines[i][0]
			front_elecon[2 * i][1] = lines[i][1]
			front_elecon[2 * i][2] = lines_old[i][0]
			front_elecon[2 * i + 1][0] = lines_old[i][0]
			front_elecon[2 * i + 1][1] = lines_old[i][1]
			front_elecon[2 * i + 1][2] = lines[i][1]
		# append new front nodes and front elecon to the table
		lip_ndtb = [np.array(x) for x in lip_ndtb]
		lip_ndtb = np.append(lip_ndtb, front)
		lip_ndtb = np.reshape(lip_ndtb, (int((len(lip_ndtb)/4)), 4))
		lip_elecon = np.append(lip_elecon, front_elecon)
		lip_elecon = np.reshape(lip_elecon, (int((len(lip_elecon)/3)), 3))
		
		# sort front node based on first column
		front_old.sort(key = lambda x: x[0])
		front_old = np.array(front_old)

		print("Extension Succeed!")

		return lip_ndtb, lip_elecon, np.array(front)[:, 1:], front_old[:, 1:]


	def extendCCW(self):
		# not a test, read disp from the table
		if (self.is_test == False):
			front = self.add_disp_from_file()
		# is a test, generate displacement randomly
		else:
			front =  self.add_disp_auto()
		# read old front, lip nodal table and elecon
		front_old, lip_ndtb, lip_elecon, lines_old = self.read_crack()

		# Rearrange the old and new front nodes in CCW order
		idx, _ = self._ccwOrder3D(np.array(front_old)[:, 1:])
		front_old = np.array(front_old)[idx]
		idx, _ = self._ccwOrder3D(np.array(front)[:, 1:])
		front = np.array(front)[idx]
		if True:
			fig = plt.figure()
			ax = fig.add_subplot(111, projection='3d')
			# Plot the curve in 3D
			ax.plot(front_old[:, 1], front_old[:, 2], front_old[:, 3])
			ax.plot(front[:, 1], front[:, 2], front[:, 3])
			ax.set_xlabel('X')
			ax.set_ylabel('Y')
			ax.set_zlabel('Z')
			ax.set_title('3D Curve')
			ax.set_zlim(-0.5, 0.5)
			# Show the plot
			plt.show()

		# Find the index of the closest points in the new and old front
		idx_old, idx_new = self._closestPoints(front_old, front)
		front_old = self._rearrange_array(front_old, idx_old)
		front = self._rearrange_array(front, idx_new)
		front_old = front_old.tolist()
		front = front.tolist()

		# renumber front
		for i in range(len(front)):
			front[i][0] = lip_ndtb[-1][0] + i + 1
		# contruct new front lines
		lines = np.zeros((len(lines_old), len(lines_old[0])))
		lines_old1 = [x[0] for x in lines_old]; lines_old2 = [x[1] for x in lines_old]
		front_old_nodes = [x[0] for x in front_old]
		for i in range(len(lines_old)):
			idx1 = np.where(front_old_nodes == lines_old1[i])[0]
			idx2 = np.where(front_old_nodes == lines_old2[i])[0]
			lines[i][0] = front[int(idx1)][0]
			lines[i][1] = front[int(idx2)][0]
		# construct new elements
		front_elecon = np.zeros((len(lines) * 2, 3))
		for i in range(len(lines)):
			front_elecon[2 * i][0] = lines[i][0]
			front_elecon[2 * i][1] = lines[i][1]
			front_elecon[2 * i][2] = lines_old[i][0]
			front_elecon[2 * i + 1][0] = lines_old[i][0]
			front_elecon[2 * i + 1][1] = lines_old[i][1]
			front_elecon[2 * i + 1][2] = lines[i][1]
		# append new front nodes and front elecon to the table
		lip_ndtb = [np.array(x) for x in lip_ndtb]
		lip_ndtb = np.append(lip_ndtb, front)
		lip_ndtb = np.reshape(lip_ndtb, (int((len(lip_ndtb)/4)), 4))
		lip_elecon = np.append(lip_elecon, front_elecon)
		lip_elecon = np.reshape(lip_elecon, (int((len(lip_elecon)/3)), 3))

		print("Extension Succeed!\n")

		return lip_ndtb,lip_elecon


	# def extendReconstructMesh(self):
	# 	# not a test, read disp from the table
	# 	if (self.is_test == False):
	# 		front = self.add_disp_from_file()
	# 	# is a test, generate displacement randomly
	# 	else:
	# 		front =  self.add_disp_auto()
	# 	# read old front, lip nodal table and elecon
	# 	front_old, lip_ndtb, lip_elecon, lines_old = self.read_crack()

	# 	# combine the crack surface with the new crack front
	# 	allPoints = np.concatenate((np.array(lip_ndtb), np.array(front)))
	# 	pcd = o3d.geometry.PointCloud()
	# 	pcd.points = o3d.utility.Vector3dVector(allPoints[:,1:])
	# 	pcd.estimate_normals()

	# 	# to obtain a consistent normal orientation
	# 	pcd.orient_normals_towards_camera_location(pcd.get_center())

	# 	# or you might want to flip the normals to make them point outward, not mandatory
	# 	pcd.normals = o3d.utility.Vector3dVector( - np.asarray(pcd.normals))

	# 	# surface reconstruction using Poisson reconstruction
	# 	mesh, _ = o3d.geometry.TriangleMesh.create_from_point_cloud_poisson(pcd, depth=2)

	# 	# paint uniform color to better visualize, not mandatory
	# 	mesh.paint_uniform_color(np.array([0.7, 0.7, 0.7]))
	# 	o3d.visualization.draw_geometries([pcd, mesh])



	def _ccwOrder3D(self, points, centroid=None):
	    n = len(points)
	    if (centroid is None):
	        centroid = np.mean(points, axis=0)
	    points_centered = points - centroid
	    angles = np.arctan2(points_centered[:, 0], points_centered[:, 1])
	    ccw_indexes = np.argsort(angles)
	    return ccw_indexes, points[ccw_indexes]

	def _ccwOrder2D(self, points, centroid=None):
	    points = points[:, 0:2]
	    n = len(points)
	    if (centroid is None):
	        centroid = np.mean(points, axis=0)
	    points_centered = points - centroid
	    angles = np.arctan2(points_centered[:, 1], points_centered[:, 0])
	    ccw_indexes = np.argsort(angles)
	    return ccw_indexes, points[ccw_indexes]

	def _closestPoints(self, points1, points2):
	    distances = np.sqrt(np.sum((points1[:, np.newaxis, :] - points2[np.newaxis, :, :])**2, axis=-1))
	    closest_idx = np.argmin(distances)
	    closest_i, closest_j = np.unravel_index(closest_idx, distances.shape)
	    return closest_i, closest_j


	def _rearrange_array(self, arr, i):
		return np.concatenate([arr[i:], arr[:i]])


	def write(self, filename, lip_ndtb, lip_elecon):
		# open file for writing
		f = open(filename, 'w')
		# print header
		f.write("***geometry\n")
		f.write("**node\n")
		# print number of nodes and dimension
		f.write("%d %d\n" % (len(lip_ndtb), len(lip_ndtb[0]) -1 ))
		# print nodal table
		for node in lip_ndtb:
			f.write('%d %f %f %f\n' %(node[0], node[1], node[2], node[3]))
		# print elecon
		f.write("**element\n")
		f.write("%d\n" %len(lip_elecon))
		count  = 0
		for ele in lip_elecon:
			count += 1
			f.write('%d s3d3 %d %d %d\n' %(count, ele[0], ele[1], ele[2]))
		f.write('***return')



	def plot(self, front, color = "green"):
		# extract data
		x = [x[1] for x in front]
		y = [x[2] for x in front]
		z = [x[3] for x in front]
		# plot
		fig = plt.figure(figsize = (10, 7))
		ax = plt.axes(projection ="3d")
		ax.scatter3D(x, y, z, color = color)
		ax.set_xlabel('X-axis', fontweight ='bold')
		ax.set_ylabel('Y-axis', fontweight ='bold')
		ax.set_zlabel('Z-axis', fontweight ='bold')
		ax.set_xlim(0, 1)
		ax.set_ylim(0, 1)
		ax.set_zlim(-0.5, 0.5)
		plt.show()




