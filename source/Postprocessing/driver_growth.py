# driver program to grow the crack front
import os
from grow_front import grower
from clean_mesh import *
import sys
import matplotlib.pyplot as plt
import numpy as np

# Ask the user to enter the filename
# filename= input("Enter the zcrack mesh filename (without quotes): ")

# Ask the user to enter the filepath
# work_dir= input("Enter the working directory (without quotes): ")

# Get filename and work_dir from arguments
filename = sys.argv[1]
work_dir = sys.argv[2]

# If work dir is not ended with a slash, add a slash
if work_dir[-1] != '/':
    work_dir += '/'
os.chdir(work_dir)


def has_sharp_change(positions, angle_threshold=30):
    # make sure positions is ordered
    def angle_between_vectors(v1, v2):
        cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
        return np.degrees(np.arccos(np.clip(cos_angle, -1, 1)))
    sharp_idx = []
    angles = []
    for i in range(0, len(positions)-1):
        vector1 = positions[i] - positions[i - 1]
        vector2 = positions[i + 1] - positions[i]
        angle = angle_between_vectors(vector1, vector2)
        if angle > angle_threshold:
            sharp_idx.append(i)
            angles.append(angle)
    # Last point
    vector1 = positions[-1] - positions[-2]
    vector2 = positions[0] - positions[-1]
    angle = angle_between_vectors(vector1, vector2)
    if angle > angle_threshold:
        sharp_idx.append(len(positions) - 1)
        angles.append(angle)
    return sharp_idx, angles

def ccwOrder3D(points, centroid=None):
    n = len(points)
    if (centroid is None):
        centroid = np.mean(points, axis=0)
    points_centered = points - centroid
    angles = np.arctan2(points_centered[:, 0], points_centered[:, 1])
    ccw_indexes = np.argsort(angles)
    return ccw_indexes, points[ccw_indexes] 


def compute_arc_length_slow(coord, point, close_loop=True):
    coord_cp = coord.copy()
    # Rearrange coord such that the point is the first point
    idx = range(len(coord_cp))
    firstPt = np.where(np.all(coord_cp==point,axis=1))[0][0]
    coord_cp = np.concatenate((coord_cp[firstPt:, :], coord_cp[0:firstPt, :]), axis=0)
    # Track the index
    idx = np.concatenate((idx[firstPt:], idx[0:firstPt]), axis=0).astype(int)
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
    return idx, arc_length, avg_arc_length



def smoothen_on_arc_length_slow(stress, coord, factor=8, std=None):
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


def identify_neighboring_points(front, sharp_idx, dist_threshold=0.03):
    sharp_points = front[sharp_idx]
    close_idx = []
    # Loop over all sharp points
    for i, point in enumerate(sharp_points):
        # select the points that are close to the sharp point
        dist = np.sqrt((front[:, 0] - point[0])**2 + (front[:, 1] - point[1])**2 + (front[:, 2] - point[2])**2)
        # sort the distance
        idx = np.argsort(dist)
        # select the points that are smaller than dist_threshold
        idx = idx[dist[idx] <= dist_threshold]
        # append to close_idx
        close_idx.append(idx)
    # concatenate close_idx
    close_idx = np.unique(np.concatenate(close_idx, axis=0))
    return close_idx


if __name__ == '__main__':
    # Define the output file name
    output_file = filename[0:-5] + '_crack_face.geof'
    mesh_inp = filename
    disp_inp = './disp.dat'
    # is_test being true means that we are assigning the crack front disp randomly
    front_grower = grower(mesh_inp, disp_inp, is_test = False)
    lip_ndtb, lip_elecon, front_positions, front_positions_old = front_grower.extend()
    #lip_ndtb, lip_elecon = front_grower.grow()
    front_grower.write(output_file, lip_ndtb, lip_elecon)

    # sort the front_positions in ccw order
    ccw_indexes, front_positions = ccwOrder3D(front_positions)
    front_positions_old = front_positions_old[ccw_indexes, :]

    # load mesh
    node, elecon = read_geof(output_file)

    # define angle threshold
    angle = 30
    # Check 1 ---------------------------------------------------------
    sharp_idx, angles = has_sharp_change(front_positions, angle_threshold=angle)
    if len(sharp_idx) > 0:
        print('There are sharp points in the crack front, those angles are (the threshold is %d degrees), local smoothening is performed: ' % angle)
        print(angles)
        # close_idx = identify_neighboring_points(front_positions_old, sharp_idx, dist_threshold=0.01) # the smoothing will be performed on those points
        # smooth disp
        disp = np.loadtxt(disp_inp)
        # reorder disp based on the first column
        disp = disp[ccw_indexes, :]
        disp_new = np.zeros_like(disp)
        disp_new[:, 0] = disp[:, 0]
        disp_new[:, 1:] = smoothen_on_arc_length_slow(disp[:, 1:], front_positions_old, std=0.08)
        disp = disp_new
        # Sort disp based on first column
        np.savetxt('./disp_smoothed.dat', disp, fmt='%d %12.9E %12.9E %12.9E')
        # re-grow the crack front
        front_grower = grower(mesh_inp, './disp_smoothed.dat', is_test = False)
        lip_ndtb, lip_elecon, front_positions, front_positions_old = front_grower.extend()
        front_grower.write(output_file, lip_ndtb, lip_elecon)   

        # sort the front_positions in ccw order
        ccw_indexes, front_positions = ccwOrder3D(front_positions)
        front_positions_old = front_positions_old[ccw_indexes, :]
        # Check 2 ---------------------------------------------------------
        sharp_idx, angles = has_sharp_change(front_positions)
        if len(sharp_idx) > 0:
            print('After first smoothing, there are still sharp points in the crack front, the magnitudes of these angels are: ')
            print(angles)
            # if max angle > 45, smooth the mesh globally
            if np.max(angles) > 45:
                print('The maximum angle is %f (>45), performing local smoothening with more neighbors' % np.max(angles))
                # close_idx = identify_neighboring_points(front_positions_old, sharp_idx, dist_threshold=0.05) 
                # smooth disp
                disp = np.loadtxt('./disp_smoothed.dat')
                # disp = disp[ccw_indexes, :]
                disp_new = np.zeros_like(disp)
                disp_new[:, 0] = disp[:, 0]
                disp_new[:, 1:] = smoothen_on_arc_length_slow(disp[:, 1:], front_positions_old, std=0.08)
                # disp[close_idx, :] = disp_new[close_idx, :]
                disp = disp_new
                # Sort disp based on first column
                np.savetxt('./disp_smoothed.dat', disp, fmt='%d %12.9E %12.9E %12.9E')
                # re-grow the crack front
                front_grower = grower(mesh_inp, './disp_smoothed.dat', is_test = False)
                lip_ndtb, lip_elecon, front_positions, front_positions_old = front_grower.extend()
                front_grower.write(output_file, lip_ndtb, lip_elecon)
                
                # Check 3---------------------------------------------------------
                # sort the front_positions in ccw order
                ccw_indexes, front_positions = ccwOrder3D(front_positions)
                front_positions_old = front_positions_old[ccw_indexes, :]
                sharp_idx, angles = has_sharp_change(front_positions)
                if len(sharp_idx) > 0:
                    print('After second smoothing, there are still sharp points in the crack front, the magnitudes of these angels are: ')
                    print(angles)
                    # if max angle > 45, smooth one more time
                    if np.max(angles) > 45:
                        print('The maximum angle is %f (>45), performing global smoothening on all crack fronts' % np.max(angles))
                        # smooth disp
                        disp = np.loadtxt('./disp_smoothed.dat')
                        # disp = disp[ccw_indexes, :]
                        disp_new = np.zeros_like(disp)
                        disp_new[:, 0] = disp[:, 0]
                        disp_new[:, 1:] = smoothen_on_arc_length_slow(disp[:, 1:], front_positions_old, std=0.08)
                        disp = disp_new
                        # Sort disp based on first column
                        np.savetxt('./disp_smoothed.dat', disp, fmt='%d %12.9E %12.9E %12.9E')
                        # re-grow the crack front
                        front_grower = grower(mesh_inp, './disp_smoothed.dat', is_test = False)
                        lip_ndtb, lip_elecon, front_positions, front_positions_old = front_grower.extend()
                        front_grower.write(output_file, lip_ndtb, lip_elecon)

                        # Check 4---------------------------------------------------------
                        # sort the front_positions in ccw order
                        ccw_indexes, front_positions = ccwOrder3D(front_positions)
                        sharp_idx, angles = has_sharp_change(front_positions)
                        if len(sharp_idx) > 0:
                            print('After third smoothing, there are still sharp points in the crack front, the magnitudes of these angels are: ')
                            print(angles)
                            # if max angle > 45, smooth one more time
                            if np.max(angles) > 45:
                                print('The maximum angle is %f (>45), performing global smoothening to the entire crack surface with trimesh' % np.max(angles))
                                print('Warning: excessive global smoothening may cause some features to be lost')
                                node, elecon = read_geof(output_file)
                                node, elecon = smoothing_mesh(node, elecon)
                                write_input_file(node, elecon, output_file)
                        else:
                            print('After third smoothing, there are no sharp points in the crack front')
                else:
                    print('After second smoothing, there are no sharp points in the crack front')
        else:
            print('After first smoothing, there are no sharp points in the crack front')
    else:
        print('There are no sharp points in the crack front')

    '''
    front_grower.plot(newfront)
    front_grower.plot(oldfront, color = "red")
    '''
    # Ask the user whether to refine the mesh
    # refine = input("Do you want to refine the mesh? (y/n): ")
    refine = 'y'
    if refine.lower() == 'y':
        # load mesh
        node, elecon = read_geof(output_file)
        # Refine the mesh
        node, elecon = remesh(node, elecon)
        # Write the refined mesh to a new file
        output_file = output_file[0:-5] + '_refined.geof'
        write_input_file(node, elecon, output_file)
