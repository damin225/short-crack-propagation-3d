# Copyright: Damin Xia
# Read Geof (Zcracks) mesh, convert to Abaqus format
import numpy as np
import os
import math
import sys

def read_input_geof(inputID, save_flag, work_dir, tolerance):

    print('Reading geof file ...')

    # Read element sets information
    numelset = 0
    elset_phase = []

    # Read element set information and write elecon to file
    eleconFile = os.path.join(work_dir, 'elecon.txt')
    with open(eleconFile, 'w') as fidw2:

        # Read each line from the input file until the elecon line is reached
        tline = inputID.readline()
        while not tline.startswith('**element'):
            tline = inputID.readline()

        tline = inputID.readline()
        tline = inputID.readline()
        match = ["c3d4 ", "c3d4r "]
        while not tline.startswith('***group'):
            for m in match:
                tline = tline.replace(m, '')
            fidw2.write(f'{tline}')
            tline = inputID.readline()

    # Read element set information
    count = 0
    tline = inputID.readline()
    while not inputID.tell() == os.fstat(inputID.fileno()).st_size:
        tline = inputID.readline()
        while tline.startswith('**elset grain'):
            numelset += 1
            tline = inputID.readline()
            elset_temp = []
            while not tline.startswith('*'):
                count += 1
                elecon_temp = [int(x) for x in tline.split()]
                elset_temp.extend(elecon_temp)
                tline = inputID.readline()
            elset_phase.append(elset_temp)

    # elset_phase = np.array(elset_phase)

    # Load element connectivity table into array
    elecon = np.loadtxt(eleconFile, dtype=int)

    # Renumber the elements
    eleconstart = elecon[0, 0]
    elecon_old = elecon[:, 0].copy()
    elecon_map = np.arange(1, elecon.shape[0] + 1)
    elecon[:, 0] = elecon_map
    # Create a dictionary for fast lookups
    lookup_dict = dict(zip(elecon_old, elecon_map))
    # Optimize the update of elset_phase
    for i, group in enumerate(elset_phase):
        elset_phase[i] = [lookup_dict.get(item, item) for item in group]
    
    # rewind the file
    inputID.seek(0)

    # Read nodal information
    tline = inputID.readline()
    while not tline.strip().startswith('**node'):
        tline = inputID.readline()

    # Write the nodes file for each of the nodes in the structure
    nodesfile = os.path.join(work_dir, 'PeriodicNodes.txt')
    with open(nodesfile, 'w') as fidw:

        # Write to PeriodicNodes.txt file first
        tline = inputID.readline()
        tline = inputID.readline()
        fidw.write(f'{tline}\n')
        while not tline.startswith('*'):
            tline = inputID.readline()
            if not tline.startswith('*'):
                fidw.write(f'{tline}\n')

    # Load node information into array
    PeriodicNodes = np.round(np.loadtxt(nodesfile), decimals=tolerance)
    Node_numbering = np.genfromtxt(nodesfile, usecols=0, dtype=int)

    # Read crack front
    tline = inputID.readline()
    while not tline.strip() == '**nset FRONT':
        tline = inputID.readline()

    tline = inputID.readline()
    Front = []

    while not tline.startswith('*'):
        Front.extend([int(x) for x in tline.split()])
        tline = inputID.readline()

    # Read each line from the input file until the lip is reached
    tline = inputID.readline()
    while not tline.strip().startswith('**nset lip'):
        tline = inputID.readline()

    tline = inputID.readline()
    Nset_lip = []
    while not tline.startswith('*'):
        Nset_lip.extend([int(x) for x in tline.split()])
        tline = inputID.readline()

    # Read master elset
    tline = inputID.readline()
    while not tline.strip().startswith('**elset SIDE0'):
        tline = inputID.readline()

    tline = inputID.readline()
    master_elset = []
    while not tline.startswith('*'):
        master_elset.extend([int(x) for x in tline.split()])
        tline = inputID.readline()

    # Read slave elset
    while not tline.strip().startswith('**elset SIDE1'):
        tline = inputID.readline()

    tline = inputID.readline()
    slave_elset = []
    while not tline.startswith('*'):
        slave_elset.extend([int(x) for x in tline.split()])
        tline = inputID.readline()

    # Read crack face
    tline = inputID.readline()
    while not tline.strip().startswith('**faset SIDE0'):
        tline = inputID.readline()

    tline = inputID.readline()
    crack_face_elecon = []
    while not tline.startswith('*'):
        crack_face_elecon.append([int(num) for num in tline[2:].split()])
        tline = inputID.readline()

    # Read crack face
    while not tline.strip().startswith('**faset SIDE1'):
        tline = inputID.readline()

    tline = inputID.readline()
    crack_face_elecon_master = []
    while not tline.startswith('*'):
        curr_face = [int(num) for num in tline[2:].split()]
        if len(curr_face) >= 1:
            crack_face_elecon_master.append(curr_face)
        tline = inputID.readline()

    # Modify slave elset
    for i in range(len(slave_elset)):
        slave_elset[i] = elecon_map[np.where(elecon_old == slave_elset[i])].astype(int)

    # Modify master elset
    for i in range(len(master_elset)):
        master_elset[i] = elecon_map[np.where(elecon_old == master_elset[i])].astype(int)

    # Switch
    temp = slave_elset
    slave_elset = master_elset
    master_elset = temp
    
    # Renumbering the node if they are not continuous
    flag_renum = 0
    if PeriodicNodes[-1, 0] != PeriodicNodes.shape[0]:
        print('WARNING: Node numbering is NOT continuous, renumbering is performed')
        PeriodicNodes_old = Node_numbering
        mapping = np.arange(1, PeriodicNodes.shape[0] + 1)
        PeriodicNodes[:, 0] = mapping
        flag_renum = 1
        # Optimized code for updating elecon
        # Create a dictionary to map old nodes to new values based on mapping
        node_mapping = {node_old: mapping_new for node_old, mapping_new in zip(PeriodicNodes_old, mapping)}
        # Vectorize the mapping process
        # Apply the mapping to each element in elecon, starting from the second column
        for j in range(1, elecon.shape[1]):
            elecon[:, j] = np.vectorize(node_mapping.get)(elecon[:, j])

        # Update front set
        Front = [mapping[np.where(PeriodicNodes_old == f)][0] for f in Front]
        FrontCoord = PeriodicNodes[Front, :]

        # Update lip set
        Nset_lip = [mapping[np.where(PeriodicNodes_old == nl)][0] for nl in Nset_lip]

        # Update crack surface
        for i in range(len(crack_face_elecon)):
            for j in range(len(crack_face_elecon[i])):
                crack_face_elecon[i][j] = mapping[np.where(PeriodicNodes_old == crack_face_elecon[i][j])]

        for i in range(len(crack_face_elecon_master)):
            for j in range(len(crack_face_elecon_master[i])):
                crack_face_elecon_master[i][j] = mapping[np.where(PeriodicNodes_old == crack_face_elecon_master[i][j])]

    else:
        print('Node numbering is continuous')
        flag_renum = 0

    format1 = '{:6d}, {:12.8f}, {:12.8f}, {:12.8f}\n'
    if flag_renum == 1:
        with open(os.path.join(work_dir, 'PeriodicNodes.txt'), 'w') as fidw:
            for row in PeriodicNodes:
                fidw.write(format1.format(int(row[0]), row[1], row[2], row[3]))

    # Save variables for debugging
    if save_flag:
        np.save(os.path.join(work_dir, 'elecon.npy'), elecon)
        np.save(os.path.join(work_dir, 'PeriodicNodes.npy'), PeriodicNodes)
        np.save(os.path.join(work_dir, 'slave_elset.npy'), slave_elset)
        np.save(os.path.join(work_dir, 'elset_phase.npy'), elset_phase)
        np.save(os.path.join(work_dir, 'Nset_lip.npy'), Nset_lip)
        np.save(os.path.join(work_dir, 'Front.npy'), Front)

    return elecon, PeriodicNodes, elset_phase, Nset_lip, np.array(slave_elset), np.array(master_elset), Front, crack_face_elecon



def identify_int(elecon, PeriodicNodes, elset_phase, Front, Nset_lip, slave_elset, master_elset, work_dir):
    # Openingset
    OpeningSet = np.setdiff1d(Nset_lip, Front)

    OpeningSetNodal = PeriodicNodes[OpeningSet-1, :]
    I = np.lexsort(OpeningSetNodal[:,2:].T)
    OpeningSet = OpeningSet[I]
    IntPair = np.array([OpeningSet[0::2], OpeningSet[1::2]])

    idx = np.argsort(IntPair[0,:])
    IntPair = IntPair[:, idx]
    OpeningSet = IntPair[0,:]
    
    # IntNormals = np.zeros((IntPair.shape[1], 3))

    # Create extra interface nodes, appending them to the node table
    ExtraNodes = np.zeros((len(OpeningSet), 4))
    ExtraNodes[:,1:4] = PeriodicNodes[OpeningSet-1,1:4]
    NodeWoutExtra = PeriodicNodes.shape[0] - len(OpeningSet)
    ExtraNodes[:,0] = IntPair[1,:]

    # Modify elecon
    elecon_new = elecon.copy()
    elecon_interface_slave = np.squeeze(elecon[slave_elset-1,:])
    for i in range(elecon_interface_slave.shape[0]):
        for j in range(1, elecon_interface_slave.shape[1]):
            mask = np.isin(IntPair[0,:], elecon_interface_slave[i,j])
            if any(mask):
                elecon_new[elecon_interface_slave[i,0]-1,j] = IntPair[1,mask]

    elecon_interface_master = np.squeeze(elecon[master_elset-1,:])
    for i in range(elecon_interface_master.shape[0]):
        for j in range(1, elecon_interface_master.shape[1]):
            mask = np.isin(IntPair[1,:], elecon_interface_master[i,j])
            if any(mask):
                elecon_new[elecon_interface_master[i,0]-1,j] = IntPair[0,mask]

    # Update elecon.txt
    np.savetxt(os.path.join(work_dir, 'elecon.txt'), elecon_new)

    return PeriodicNodes, NodeWoutExtra, elecon_new, ExtraNodes, OpeningSet, IntPair


def find_face_nodes(nodes):

    print('Identifying node sets ...')

    # Find the minimum and maximum x, y, and z coordinates
    min_x, min_y, min_z = np.min(nodes[:, 1:4], axis=0)
    max_x, max_y, max_z = np.max(nodes[:, 1:4], axis=0)

    # Find the indices of the corner nodes
    corner_indices = [
        np.where((nodes[:, 1] == min_x) & (nodes[:, 2] == min_y) & (nodes[:, 3] == min_z))[0][0],
        np.where((nodes[:, 1] == max_x) & (nodes[:, 2] == min_y) & (nodes[:, 3] == min_z))[0][0],
        np.where((nodes[:, 1] == min_x) & (nodes[:, 2] == max_y) & (nodes[:, 3] == min_z))[0][0],
        np.where((nodes[:, 1] == max_x) & (nodes[:, 2] == max_y) & (nodes[:, 3] == min_z))[0][0],
        np.where((nodes[:, 1] == min_x) & (nodes[:, 2] == min_y) & (nodes[:, 3] == max_z))[0][0],
        np.where((nodes[:, 1] == max_x) & (nodes[:, 2] == min_y) & (nodes[:, 3] == max_z))[0][0],
        np.where((nodes[:, 1] == min_x) & (nodes[:, 2] == max_y) & (nodes[:, 3] == max_z))[0][0],
        np.where((nodes[:, 1] == max_x) & (nodes[:, 2] == max_y) & (nodes[:, 3] == max_z))[0][0]
    ]
    corner_nodes = nodes[corner_indices, 0].astype(int)

    # Find the indices of the face nodes
    x_negative_indices = np.where(nodes[:, 1] == min_x)[0]
    x_negative_nodes = nodes[x_negative_indices, 0].astype(int)
    x_positive_indices = np.where(nodes[:, 1] == max_x)[0]
    x_positive_nodes = nodes[x_positive_indices, 0].astype(int)

    y_negative_indices = np.where(nodes[:, 2] == min_y)[0]
    y_negative_nodes = nodes[y_negative_indices, 0].astype(int)
    y_positive_indices = np.where(nodes[:, 2] == max_y)[0]
    y_positive_nodes = nodes[y_positive_indices, 0].astype(int)

    z_negative_indices = np.where(nodes[:, 3] == min_z)[0]
    z_negative_nodes = nodes[z_negative_indices, 0].astype(int)
    z_positive_indices = np.where(nodes[:, 3] == max_z)[0]
    z_positive_nodes = nodes[z_positive_indices, 0].astype(int)

    return corner_nodes, x_negative_nodes, x_positive_nodes, y_negative_nodes, y_positive_nodes, z_negative_nodes, z_positive_nodes

def find_common_face(elecon, slave_elset, master_elset, intPair, Front):
    np.savetxt('slave_elset.txt', slave_elset, fmt='%d')
    # extract slave and master element faces
    slave_faces = extract_faces(np.squeeze(elecon[slave_elset-1, 1:]))
    master_faces = extract_faces(np.squeeze(elecon[master_elset-1, 1:]))
    slave_faces_copy = slave_faces.copy()
    master_faces_copy = master_faces.copy()

    # replace slave nodes with corresponding master nodes
    for i in range(intPair.shape[1]):
        slave_faces_copy[slave_faces_copy == intPair[1, i]] = intPair[0, i]
    slave_faces_copy = np.sort(slave_faces_copy, axis=1)
    mask = np.any(np.isin(slave_faces_copy, Front), axis=1)
    slave_faces_copy = slave_faces_copy[~mask]

    # replace master nodes with corresponding slave nodes
    for i in range(intPair.shape[1]):
        master_faces_copy[master_faces_copy == intPair[0, i]] = intPair[1, i]
    master_faces_copy = np.sort(master_faces_copy, axis=1)
    mask = np.any(np.isin(master_faces_copy, Front), axis=1)
    master_faces_copy = master_faces_copy[~mask]

    # find common rows in A and B
    common_faces_master = find_common_rows(slave_faces_copy, np.sort(master_faces, axis=1))

    # find common rows in A and B
    common_faces_slave = find_common_rows(master_faces_copy, np.sort(slave_faces, axis=1))

    # Sort the common faces based on row 0
    common_faces_master = common_faces_master[np.argsort(common_faces_master[:, 0])]
    common_faces_slave = common_faces_slave[np.argsort(common_faces_slave[:, 0])]

    return common_faces_slave, common_faces_master

# Function to find common rows between two 2D numpy arrays
def find_common_rows(arr1, arr2):
    a = set((tuple(i) for i in arr1))
    b = set((tuple(i) for i in arr2))
    return np.array(list(a.intersection(b)))

# function to extract faces from element connectivity table
def extract_faces(elems):
    faces = np.concatenate((elems[:,[0, 1, 2]], elems[:,[0, 1, 3]],
                            elems[:,[0, 2, 3]], elems[:,[1, 2, 3]]), axis=0)
    return faces


def write_abq_input(fidCPFE, PeriodicNodes, elecon_new, elset_phase, IntPair, x_negative_nodes, x_positive_nodes, y_negative_nodes, y_positive_nodes, z_negative_nodes, z_positive_nodes, CORNERS, slave_elset, ExtraNodes, Front, master_elset, work_dir):
    
    print('Writing ...')

    crack_face_elecon_slave, crack_face_elecon_master = find_common_face(elecon_new, slave_elset, master_elset, IntPair, Front)

    np.savetxt(work_dir + 'slave_faset.txt', crack_face_elecon_slave, fmt='%d')
    np.savetxt(work_dir + 'master_faset.txt', crack_face_elecon_master, fmt='%d')
    
    print("To alter settings in Abaqus input file, modify function write_abq_input")
    
    # write headings
    fidCPFE.write('*Heading\n')
    fidCPFE.write('*Preprint, echo=NO, model=NO, history=NO, contact=NO\n')
    fidCPFE.write('*Part, name=PART-1\n')
    
    # write nodal coordinates
    fidCPFE.write('*Node\n')
    for i in range(PeriodicNodes.shape[0]):
        fidCPFE.write('  {},{},{},{}\n'.format(int(PeriodicNodes[i,0]), PeriodicNodes[i,1], PeriodicNodes[i,2], PeriodicNodes[i,3]))
    
    # write element connectivity table
    fidCPFE.write('*Element, type=C3D4\n')
    for i in range(elecon_new.shape[0]):
        fidCPFE.write('{},{},{},{},{}\n'.format(elecon_new[i,0], elecon_new[i,1], elecon_new[i,2], elecon_new[i,3], elecon_new[i,4]))
    
    # --master node set
    MASTER_NODESET = np.sort(np.concatenate([IntPair[0,:], Front]))
    fidCPFE.write('*Nset, nset=MASTER_NODESET\n')
    numline = int(np.ceil(len(MASTER_NODESET)/16))
    for j in range(numline-1):
        line = MASTER_NODESET[(j*16):((j+1)*16)]
        fidCPFE.write('{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n'.format(*line))
    line = MASTER_NODESET[((numline-1)*16):]
    if len(line) > 0:
        # write the last line which has length = len(line)
        fmt = '{},'*(len(line)-1) + '{}\n'
        fidCPFE.write(fmt.format(*line)) 
    
    # --slave node set
    SLAVE_NODESET = np.sort(np.concatenate([IntPair[1,:], Front]))
    fidCPFE.write('*Nset, nset=SLAVE_NODESET\n')
    numline = int(np.ceil(len(SLAVE_NODESET)/16))
    for j in range(numline-1):
        line = SLAVE_NODESET[(j*16):((j+1)*16)]
        fidCPFE.write('{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n'.format(*line))
    line = SLAVE_NODESET[((numline-1)*16):]
    if len(line) > 0:
        # write the last line which has length = len(line)
        fmt = '{},'*(len(line)-1) + '{}\n'
        fidCPFE.write(fmt.format(*line)) 
    
    fidCPFE.write('*Elset, elset=slave_elset\n')

    numline = math.ceil(len(slave_elset)/16)
    for j in range(1, numline):
        line = ','.join(['%5d' % x for x in slave_elset[(j-1)*16:j*16]])
        fidCPFE.write((line + '\n'))
    line = ','.join(['%5d' % x for x in slave_elset[(numline-1)*16:len(slave_elset)]])
    fidCPFE.write((line + '\n'))

    fidCPFE.write('*Elset, elset=master_elset\n')
    numline = math.ceil(len(master_elset)/16)
    for j in range(1, numline):
        line = ','.join(['%5d' % x for x in master_elset[(j-1)*16:j*16]])
        fidCPFE.write((line + '\n'))
    line = ','.join(['%5d' % x for x in master_elset[(numline-1)*16:len(master_elset)]])
    fidCPFE.write((line + '\n'))

    # write grain sets
    manual = 0 # manually override
    if (manual == 1):
        numelset = 146
    else:
        numelset = len(elset_phase)
        for i in range(numelset):
            fidCPFE.write(('*Elset, elset=poly%d\n' % (i+1)))
            numline = math.ceil(len(elset_phase[i])/16)
            for j in range(1, numline):
                line = ','.join(['%5d' % x for x in elset_phase[i][(j-1)*16:j*16]])
                fidCPFE.write((line + '\n'))
            line = ','.join(['%5d' % x for x in elset_phase[i][(numline-1)*16:len(elset_phase[i])]])
            fidCPFE.write((line + '\n'))

    fidCPFE.write('** Sections\n')
    for i in range(numelset):
        fidCPFE.write(('** Section: Section-%d-SET-%d\n' % (i+1, i+1)))
        fidCPFE.write(('*Solid Section, elset=poly%d, controls=EC-1,material=ELSET%d_DAMAGE\n' % (i+1, i+1)) )
        fidCPFE.write(',\n')
    fidCPFE.write('*End Part\n')

    #--write Assembly
    fidCPFE.write('*Assembly, name=Assembly\n')
    fidCPFE.write('**\n')
    fidCPFE.write('*Instance, name=PART-1-1, part=PART-1\n')
    fidCPFE.write('*End Instance\n')

    # write boundary condition sets

    #--interface node set
    INTNODEWITHDOUBLE = np.concatenate((IntPair[0,:], IntPair[1,:], ExtraNodes[:,0]))
    fidCPFE.write(('*Nset, nset=INTNODEWITHDOUBLE, instance=PART-1-1\n'))
    numline = math.ceil(len(INTNODEWITHDOUBLE)/16)
    for j in range(1, numline):
        line = ','.join(['%5d' % x for x in INTNODEWITHDOUBLE[(j-1)*16:j*16]])
        fidCPFE.write((line + '\n'))
    line = ','.join(['%5d' % x for x in INTNODEWITHDOUBLE[(numline-1)*16:len(INTNODEWITHDOUBLE)]])
    fidCPFE.write((line + '\n'))

    #--front node set
    fidCPFE.write('*Nset, nset=front, instance=PART-1-1\n')
    numline = math.ceil(len(Front)/16)
    for j in range(1, numline):
        line = ','.join(['%5d' % x for x in Front[(j-1)*16:j*16]])
        fidCPFE.write((line + '\n'))
    line = ','.join(['%5d' % x for x in Front[(numline-1)*16:len(Front)]])
    fidCPFE.write((line + '\n'))

    #--face node sets
    # x- face
    fidCPFE.write('*Nset, nset=x-, instance=PART-1-1\n')
    numline = math.ceil(len(x_negative_nodes)/16)
    for j in range(1, numline):
        line = ','.join(['%5d' % x for x in x_negative_nodes[(j-1)*16:j*16]])
        fidCPFE.write((line + '\n') )
    line = ','.join(['%5d' % x for x in x_negative_nodes[(numline-1)*16:len(x_negative_nodes)]])
    fidCPFE.write((line + '\n') )
    # x+ face
    fidCPFE.write('*Nset, nset=x+, instance=PART-1-1\n' )
    numline = math.ceil(len(x_positive_nodes)/16)
    for j in range(1, numline):
        line = ','.join(['%5d' % x for x in x_positive_nodes[(j-1)*16:j*16]])
        fidCPFE.write((line + '\n') )
    line = ','.join(['%5d' % x for x in x_positive_nodes[(numline-1)*16:len(x_positive_nodes)]])
    fidCPFE.write((line + '\n') )
    # y- face
    fidCPFE.write('*Nset, nset=y-, instance=PART-1-1\n' )
    numline = math.ceil(len(y_negative_nodes)/16)
    for j in range(1, numline):
        line = ','.join(['%5d' % x for x in y_negative_nodes[(j-1)*16:j*16]])
        fidCPFE.write((line + '\n') )
    line = ','.join(['%5d' % x for x in y_negative_nodes[(numline-1)*16:len(y_negative_nodes)]])
    fidCPFE.write((line + '\n') )
    # y+ face
    fidCPFE.write('*Nset, nset=y+, instance=PART-1-1\n' )
    numline = math.ceil(len(y_positive_nodes)/16)
    for j in range(1, numline):
        line = ','.join(['%5d' % x for x in y_positive_nodes[(j-1)*16:j*16]])
        fidCPFE.write((line + '\n') )
    line = ','.join(['%5d' % x for x in y_positive_nodes[(numline-1)*16:len(y_positive_nodes)]])
    fidCPFE.write((line + '\n') )
    # z- face
    fidCPFE.write('*Nset, nset=z-, instance=PART-1-1\n' )
    numline = math.ceil(len(z_negative_nodes)/16)
    for j in range(1, numline):
        line = ','.join(['%5d' % x for x in z_negative_nodes[(j-1)*16:j*16]])
        fidCPFE.write((line + '\n') )
    line = ','.join(['%5d' % x for x in z_negative_nodes[(numline-1)*16:len(z_negative_nodes)]])
    fidCPFE.write((line + '\n') )
    # z+ face
    fidCPFE.write('*Nset, nset=z+, instance=PART-1-1\n' )
    numline = math.ceil(len(z_positive_nodes)/16)
    for j in range(1, numline):
        line = ','.join(['%5d' % x for x in z_positive_nodes[(j-1)*16:j*16]])
        fidCPFE.write((line + '\n') )
    line = ','.join(['%5d' % x for x in z_positive_nodes[(numline-1)*16:len(z_positive_nodes)]])
    fidCPFE.write((line + '\n') )

    # node set for each grain
    for i in range(len(elset_phase)):
        allNodes = np.unique(np.squeeze(elecon_new[np.array(elset_phase[i])-1, 1:]))
        elsetName = f"grain{i+1}"
        fidCPFE.write(f"*Nset, nset={elsetName},instance=PART-1-1\n")
        numline = np.ceil(len(allNodes)/16)
        for j in range(int(numline)-1):
            start_idx = j*16
            end_idx = (j+1)*16
            line = ",".join([f"{n:5d}" for n in allNodes[start_idx:end_idx]])
            fidCPFE.write(f"{line}\n")
        line = ",".join([f"{n:5d}" for n in allNodes[(int(numline)-1)*16:]])
        fidCPFE.write(f"{line}\n")

    # corner node set
    fidCPFE.write("*Nset, nset=corner,instance=PART-1-1\n")
    line = ",".join([f"{n:d}" for n in CORNERS])
    fidCPFE.write(f"{line}\n")

    # all element set
    fidCPFE.write("*Nset, nset=all, internal, instance=PART-1-1, generate\n")
    line = f"1,{len(PeriodicNodes)},1\n"
    fidCPFE.write(line)

    fidCPFE.write("*End Assembly\n")

    # write element controls and amplitude
    fidCPFE.write("** ELEMENT CONTROLS\n")
    fidCPFE.write("*Section Controls, name=EC-1, hourglass=ENHANCED\n")
    fidCPFE.write("1., 1., 1.\n")
    fidCPFE.write("*Amplitude, name=AMP-1\n")
    fidCPFE.write("             0.,              0.,            0.25,              1.,             0.5,              0.\n")

    # write materials
    fidCPFE.write("**\n")
    fidCPFE.write("** MATERIALS\n")
    fidCPFE.write("**\n")
    for i in range(len(elset_phase)):
        fidCPFE.write(f"*Material, name=ELSET{i+1}_DAMAGE\n")
        fidCPFE.write("*Depvar\n")
        if manual == 1:
            fidCPFE.write("    484,\n")
        else:
            fidCPFE.write("    70,\n")
        fidCPFE.write("*User Material, constants=2\n")
        fidCPFE.write("1.,1.\n")
    
    # write interaction properties
    fidCPFE.write("** INTERACTION PROPERTIES\n")
    fidCPFE.write("*Surface Interaction, name=IntProp-1\n")
    fidCPFE.write("1.,\n")
    fidCPFE.write("*Friction\n")
    fidCPFE.write("0.,\n")
    fidCPFE.write("*Surface Behavior, penalty\n")

    # write boundary conditions
    # fixed B.C.
    fidCPFE.write("** Fixed Constraints\n")
    fidCPFE.write("** BOUNDARY CONDITIONS\n")
    fidCPFE.write("*Boundary\n")
    fidCPFE.write("** Name: fix_x Type: Displacement/Rotation\n")
    fidCPFE.write("*Boundary\n")
    fidCPFE.write("z-, 1, 1\n")
    fidCPFE.write("** Name: fix_y Type: Displacement/Rotation\n")
    fidCPFE.write("*Boundary\n")
    fidCPFE.write("z-, 2, 2\n")
    fidCPFE.write("** Name: fix_z Type: Displacement/Rotation\n")
    fidCPFE.write("*Boundary\n")
    fidCPFE.write("z-, 3, 3\n")

    # write interactions
    fidCPFE.write("** INTERACTIONS\n")
    fidCPFE.write("** Interaction: Int-1\n")
    fidCPFE.write("*Contact\n")
    fidCPFE.write("*Contact Inclusions, ALL EXTERIOR\n")
    fidCPFE.write("*Contact Property Assignment\n")
    fidCPFE.write(" ,  , IntProp-1\n")

    # write step 1
    fidCPFE.write("** STEP: Step-1\n")
    fidCPFE.write("*Step, name=Step-1, nlgeom=NO, inc=20000\n")
    fidCPFE.write("*Static\n")
    fidCPFE.write("1e-03, 0.5, 1e-09, 0.02\n")

    #--boundary condition in step1
    fidCPFE.write('** BOUNDARY CONDITIONS\n')
    fidCPFE.write('** Name: disp Type: Displacement/Rotation\n')
    fidCPFE.write('*Boundary, amplitude=AMP-1\n')
    fidCPFE.write('z+, 3, 3, 0.01\n')
    fidCPFE.write('** Name: fix_rot1 Type: Displacement/Rotation\n')
    fidCPFE.write('*Boundary\n')
    fidCPFE.write('z-, 4, 4\n')
    fidCPFE.write('** Name: fix_rot2 Type: Displacement/Rotation\n')
    fidCPFE.write('*Boundary\n')
    fidCPFE.write('z-, 5, 5\n')
    fidCPFE.write('** Name: fix_rot3 Type: Displacement/Rotation\n')
    fidCPFE.write('*Boundary\n')
    fidCPFE.write('z-, 6, 6\n')

    # write controls
    fidCPFE.write("** CONTROLS\n")
    fidCPFE.write("*Controls, reset\n")
    fidCPFE.write("*Controls, parameters=time incrementation\n")
    fidCPFE.write("20, 20, , 20, , , , 20, , , \n")

    # write the rest stuff
    fidCPFE.write("*Output, field\n")
    fidCPFE.write("*Node Output\n")
    fidCPFE.write("CF, RF, U\n")
    fidCPFE.write("*Element Output, directions=YES\n")
    fidCPFE.write("COORD, IVOL, LE, PE, PEEQ, PEMAG, S, SDV76, SDV77, SDV78, SDV79, SDV80, SDV81\n")
    fidCPFE.write("** HISTORY OUTPUT: H-Output-1\n")
    fidCPFE.write("*Output, history, variable=PRESELECT\n")
    fidCPFE.write("*End Step\n")

if __name__ == '__main__':

    # Define global variables
    tolerance = 15
    save_flag = False

    # work_dir = '../../crack3/'
    # file = 'RVE3.geof'

    # Get the input file name and work directory from the command line
    work_dir = sys.argv[1]
    file = sys.argv[2]
    # If work directory does not end with a slash, add one
    if work_dir[-1] != '/':
        work_dir = work_dir + '/'

    # Open the original input file that DOES NOT yet contain periodic boundaries
    with open(os.path.join(work_dir, file), 'r') as fid:
        (elecon, PeriodicNodes, elset_phase, Nset_lip, slave_elset, 
        master_elset, Front, crack_face_elecon) = read_input_geof(fid, save_flag, work_dir, tolerance)
    
    # Identify interface nodes
    PeriodicNodes, NodeWoutExtra, elecon, ExtraNodes, OpeningSet, IntPair = \
        identify_int(elecon, PeriodicNodes, elset_phase, Front, Nset_lip, slave_elset, master_elset, work_dir)

    # Identify the corner nodes, face nodes
    corner_nodes, x_negative_nodes, x_positive_nodes, y_negative_nodes, y_positive_nodes, z_negative_nodes, z_positive_nodes = \
        find_face_nodes(PeriodicNodes)
    
    # Write the input file for CPFE
    with open(os.path.join(work_dir, 'tension_linear.inp'), 'w') as fidCPFE:
        write_abq_input(fidCPFE, PeriodicNodes, elecon, elset_phase, IntPair, x_negative_nodes, x_positive_nodes, y_negative_nodes, y_positive_nodes, z_negative_nodes, z_positive_nodes, \
                        corner_nodes, slave_elset, ExtraNodes, Front, master_elset, work_dir)


