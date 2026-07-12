import numpy as np
import matplotlib.pyplot as plt
from util import *
import pandas as pd


def plot_CTD_position():
    CTDPosition = np.loadtxt('../intersectPts.txt')
    # inEle = np.load('../inEle.npy')

    triangles = np.array([[0, 1, 2]])

    # # Plot the tet mesh
    # fig = plt.figure()
    # ax = fig.add_subplot(111, projection='3d')
    # for i, vertices in enumerate(inEle):
    #     idx = np.where(vertices[:, -1]==0)[0]
    #     vertices = vertices[idx, :]
    #     ax.triplot(vertices[:,0], vertices[:,1], triangles, c='k')
    #     ax.scatter(CTDPosition[i, 0], CTDPosition[i, 1], c='b')
    # plt.show()


    # read mesh info
    u = util()
    nodes, elecon, intPair, boundary_nodes = u.read_microinput('./MicroInput.inp', extra=True)
    # animation
    fig = plt.figure(0)
    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['font.serif'] = ['Times New Roman'] + plt.rcParams['font.serif']
    plt.rcParams.update({'font.size': 10})
    ax = fig.add_subplot(111, projection='3d')
    # ax.xaxis.pane.fill = False
    # ax.yaxis.pane.fill = False
    # ax.zaxis.pane.fill = False
    ax.xaxis.pane.set_edgecolor('k')
    ax.yaxis.pane.set_edgecolor('k')
    ax.zaxis.pane.set_edgecolor('k')


    # Highligh CTD points and elements they are in
    # for i, vertices in enumerate(inEle):
    #     idx = np.where(vertices[:, -1]==0)[0]
    #     vertices = vertices[idx, :]
    #     ax.plot_trisurf(vertices[:,0], vertices[:,1], vertices[:,2], triangles=triangles, edgecolors='r', color='w', alpha=0)
    ax.scatter3D(CTDPosition[:, 0], CTDPosition[:, 1], CTDPosition[:, 2], c='k', s=10)

    highlights = np.array([0.568756, 0.613465, -0.005244])
    ax.scatter3D(highlights[0], highlights[1], highlights[2], c='r', s=30)

    plt.xlabel('X')
    plt.ylabel('Y')
    ax.set_zlabel('Z')
    # plt.axis('off')
    nodes_ori = nodes
    nodes = nodes_ori
    # visulization
    # plot base mesh
    u.plotMesh(ax, nodes, elecon, col='w', show = False, alpha=0, edgecolors='k', linewidths=0.06)
    plt.show()


def plot_CTD():
    CTDPosition = np.loadtxt('./intersectPts.txt')
    CTDMax = np.load('./CTDMax.npy')
    CTDInterploate = CTDPosition + CTDMax*10
    sep1CPFE, sep2CPFE, sep3CPFE = get_CPFE_sep()
    sepCPFE = to_pd(sep1CPFE, sep2CPFE, sep3CPFE)
    # plot
    # read mesh info
    u = util()
    nodes, elecon, intPair, boundary_nodes = u.read_microinput('./MicroInput.inp', extra=True)
    # plots
    fig = plt.figure(0)
    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['font.serif'] = ['Times New Roman'] + plt.rcParams['font.serif']
    plt.rcParams.update({'font.size': 8})
    ax = fig.add_subplot(111, projection='3d')
    ax.xaxis.pane.fill = False
    ax.yaxis.pane.fill = False
    ax.zaxis.pane.fill = False
    ax.xaxis.pane.set_edgecolor('k')
    ax.yaxis.pane.set_edgecolor('k')
    ax.zaxis.pane.set_edgecolor('k')

    ax.view_init(elev=30., azim=-90)
    ax.set_zlim([-0.05, 0.05])
    plt.xlim([0.3, 0.7])
    plt.ylim([0.3, 0.7])
    plt.yticks([0.3, 0.4, 0.5, 0.6, 0.7])
    plt.xlabel('X')
    plt.ylabel('Y')
    ax.set_zlabel('Z')

    nodes_ori = nodes
    # visulization
    # plot base mesh
    nodes = u.add_disp(nodes_ori, sepCPFE, intPair, scale = 10, separate=False)
    u.plotMesh(ax, nodes, elecon, col='r', show = False, alpha=0.5, edgecolors='k', linewidths=0.05)
    u.plotMesh(ax, nodes_ori, elecon, col='gray', show = False, alpha=0.3, edgecolors='k', linewidths=0.06)
    # scale means the scaling factor, default 1
    # Highligh CTD points and elements they are in
    ax.scatter3D(CTDInterploate[:, 0], CTDInterploate[:, 1], CTDInterploate[:, 2], c='k', s=10)

    plt.show()


# read CPFE separation history
def get_CPFE_sep():
    # read deformation history
    CPFE_defor = pd.read_csv(r'./CPFE_defor.csv')
    # get separation field
    sep1 = CPFE_defor['u1_master'] - CPFE_defor['u1_slave']
    sep2 = CPFE_defor['u2_master'] - CPFE_defor['u2_slave']
    sep3 = CPFE_defor['u3_master'] - CPFE_defor['u3_slave']
    # reshape separation
    return np.array(sep1), \
           np.array(sep2), \
           np.array(sep3)
           

def to_pd(sepx, sepy, sepz):
    data = np.zeros([sepx.shape[0], 5])
    df = pd.DataFrame(data, columns=['Crack','Pair', 'X', 'Y', 'Z'])
    df['Crack'] = 1
    df['Pair'] = np.arange(1, sepy.shape[0] + 1)
    df['X'] = sepx
    df['Y'] = sepy
    df['Z'] = sepz
    return df

if __name__ == '__main__':
    plot_CTD_position()
