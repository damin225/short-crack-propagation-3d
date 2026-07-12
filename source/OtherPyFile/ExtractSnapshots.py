from odbAccess import*
import numpy as np

# access odb File
odbFile = openOdb(path='./tension.odb')

# current step: only 1
lastStep=odbFile.steps['Step-1']

# interface node sets
assembly = odbFile.rootAssembly
intNodes = assembly.nodeSets['INTNODEWITHDOUBLE']

num_incr = len(lastStep.frames)
for incr in [22]: #range(num_incr):	
	lastFrame = lastStep.frames[incr]
	#if incr == 0:
	DisPlacement = np.array([value.data[0:3] for value in lastFrame.fieldOutputs['U'].getSubset(region=intNodes).values])
	#else:
	#	DisPlacement = np.concatenate((DisPlacement, np.array([value.data[0:3] for value in lastFrame.fieldOutputs['U'].getSubset(region=intNodes).values])))

# open file for writting
defor_his=open('./CPFE_defor.csv','w')

# write header
defor_his.write('u1_master,u1_slave,u2_master,u2_slave,u3_master,u3_slave\n')
num_nodes = len(intNodes.nodes[0])
for i in range(int(num_nodes)/2):
	idx_master = [j*num_nodes + i for j in [0]]
	idx_slave = [j*num_nodes + i + int(num_nodes)/2 for j in [0]]
	temp_master = DisPlacement[idx_master]
	temp_slave = DisPlacement[idx_slave]
	for j in range(temp_slave.shape[0]):
		defor_his.write('%20.12E, %20.12E, %20.12E, %20.12E, %20.12E, %20.12E\n'% \
			(temp_master[j, 0], temp_slave[j, 0], temp_master[j, 1], temp_slave[j, 1], temp_master[j, 2], temp_slave[j, 2]))

defor_his.close()
