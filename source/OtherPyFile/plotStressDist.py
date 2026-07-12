import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import pywt
import time


def smoothen_stress(stress, coord):
    stress_avg = []
    # Compute the average distance between all points
    dist = np.sqrt((coord[:, 0] - coord[:, 0][:, np.newaxis])**2 + \
                   (coord[:, 1] - coord[:, 1][:, np.newaxis])**2 + \
                   (coord[:, 2] - coord[:, 2][:, np.newaxis])**2)
    avg_dist = np.mean(dist[dist > 0])
    h = avg_dist * 0.25
    # Loop over all points
    for point in coord:
        # compute the distance between the point and all other points
        dist = np.sqrt((coord[:, 0] - point[0])**2 + (coord[:, 1] - point[1])**2 + \
                       (coord[:, 2] - point[2])**2)
        # compute the weight for each point based on the distance from a normal distribution
        weight = np.exp(-dist**2 / (2.0 * h**2))
        # normalize the weight
        weight /= np.sum(weight)
        # compute the weighted average of the stress
        stress_avg.append(np.sum(stress * weight[:, np.newaxis], axis=0))
    return np.array(stress_avg)


def compute_arc_length(coord, point, close_loop=True):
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
    idx = np.where(coord_cp[:, 0] == point[0])[0][0]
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



def smoothen_stress_arc_length(stress, coord, factor=8, std=None):
    # Loop over all points
    stress_avg = []
    for i, point in enumerate(coord):
        # Compute the arc length
        idxccw, arc_length, h = compute_arc_length(coord, point)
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


def smooth_by_filtering(y):
    # apply discrete wavelet transform to each column of y
    wavelet = 'db4'  # type of wavelet to use
    level = 3       # number of levels in DWT
    n = y.shape[0]
    y_smooth = []
    for i in range(6):
        coeffs = pywt.wavedec(y[:, i], wavelet, level=level)
        sigma = np.median(np.abs(coeffs[-level])) / 0.6745
        threshold = sigma * np.sqrt(2 * np.log(n))
        for j in range(1, len(coeffs)):
            coeffs[j] = pywt.threshold(coeffs[j], threshold, mode='soft')
        y_smooth.append(pywt.waverec(coeffs, wavelet))
    return np.array(y_smooth)


def mesh_convergence():
    fig = plt.figure()
    ax = fig.add_subplot(111)
    fig.set_size_inches(12, 6)
    plt.rcParams.update({'font.size': 12})

    legends = ['refine0', 'refine1', 'refine2']
    colors = ['b', 'g', 'r']
    for file in ['../../archieved/precrack/maxS_nonsmooth.txt', \
                 '../../precrack_refine1/maxS_unweighted.txt', \
                 '../../archieved/precrack_refine2/maxS.txt'\
                 ]:
        # load data
        # file = '../../precrack_refine1/maxS_unweighted.txt'
        data = np.loadtxt(file, delimiter=',')

        # Extract stress from data
        stress = data[:, 3:]

        # Extract the coordinates
        coord = data[:, 0:3]

        # Compute the center 
        center = np.mean(coord, axis=0)

        # Compute the angle between the center and the point (in degree)
        angle = np.arctan2(coord[:, 1] - center[1], coord[:, 0] - center[0]) * 180.0 / np.pi

        # sort the data according to the angle
        idx = np.argsort(angle)
        angle = angle[idx]
        stress = stress[idx, :]
        coord = coord[idx, :]

        # Compute arc length w.r.t the first point
        _, arc_length, _ = compute_arc_length(coord, coord[0, :], close_loop=False)

        # stress_smooth = smooth_by_filtering(stress).T

        # Smoothen the stress
        stress_smooth = smoothen_stress_arc_length(stress, coord, std=0.04)

        ax.plot(arc_length, stress_smooth[:, 2], linewidth=3.0, label=legends.pop(0), color=colors.pop(0))
        ax.set_xlabel('Arc Length')
        ax.set_ylabel('S33')
        ax.set_title('S33 as a function of arc length, std = 0.04')
        ax.legend()
    
    plt.show()

def plot_smooth_stress():

    # load data
    file = '/home/damin/Desktop/cluster_file/Paper4/CPFE_auto/crack6/directions.txt'
    data = np.loadtxt(file, delimiter=',')

    # Extract stress from data
    stress = data[:, 3:]

    # Extract the coordinates
    coord = data[:, 0:3]

    # Compute the center 
    center = np.mean(coord, axis=0)

    # Compute the angle between the center and the point (in degree)
    angle = np.arctan2(coord[:, 1] - center[1], coord[:, 0] - center[0]) * 180.0 / np.pi

    # sort the data according to the angle
    idx = np.argsort(angle)
    angle = angle[idx]
    stress = stress[idx, :]
    coord = coord[idx, :]

    # Compute arc length w.r.t the first point
    _, arc_length, _ = compute_arc_length(coord, coord[0, :], close_loop=False)

    # stress_smooth = smooth_by_filtering(stress).T

    # Smoothen the stress
    # Timing the code
    start = time.time()
    # stress_smooth = smoothen_stress_arc_length(stress, coord, std=0.04)
    end = time.time()
    print('Time elapsed: {} seconds'.format(end - start))

    # plot the stress value as a function of the angle
    # plot the stress value as a function of the angle
    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.plot(arc_length, stress[:, 1], linewidth=3.0)
    ax.set_xlabel('Arc Length')
    ax.set_ylabel('S33')
    ax.set_title('S33 as a function of arc length, std = 0.04')
    
    plt.show()

if __name__ == '__main__':

    # Timing the code
    plot_smooth_stress()
    
    # mesh_convergence()



