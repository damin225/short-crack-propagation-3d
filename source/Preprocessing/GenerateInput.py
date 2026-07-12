# A driver program to generate inputs for CPFE

import sys
import os
import subprocess

# Add field output to the quadratic tets
def add_field_output(work_dir):
    # read and write every line in tension_quadratic.inp
    with open(work_dir + 'tension_linear_hybrid.inp', 'r') as f:
    # with open(work_dir + 'tension_quadratic.inp', 'r') as f:
        lines = f.readlines()
    with open(work_dir + 'tension_linear_hybrid.inp', 'w') as f:
    # with open(work_dir + 'tension_quadratic.inp', 'w') as f:
        for line in lines:
            if 'CF, RF, U' in line:
                f.write(line)
                f.write('*Element Output, directions=YES\n')
                f.write('COORD, IVOL, LE, S, SDV7, SDV8, SDV9, SDV10, SDV11, SDV12\n')
                # f.write('COORD, IVOL, LE, S, SDV76, SDV77, SDV78, SDV79, SDV80, SDV81\n')
            else:
                f.write(line)


if __name__ == '__main__':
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
    # Write the work_dir to work_dir.txt
    with open('work_dir.txt', 'w') as f:
        f.write(work_dir)
    
    # Matlab command line to run WriteCPFE.m
    # matlab_command = "matlab -nodisplay -nosplash -nodesktop -r \"file=\'" + filename + "\'; work_dir=\'" + work_dir + "\';WriteCPFE; exit\""

    # Change matlab to python
    python_command = "python WriteCPFE.py " + work_dir + " " + filename
    # Run the command
    print('--------------------------------------------------')
    print('Converting %s to Abaqus input file ...' %filename)
    print('--------------------------------------------------')
    # os.system(matlab_command)
    os.system(python_command)
    

    # Convert linear tets to quadratic tets
    print('--------------------------------------------------')
    print('Converting linear tets to hybrid tets ...')
    print('--------------------------------------------------')
    subprocess.call("/cm/shared/apps/SIMULIA/var/Commands/abq2020 cae -noGUI Linear2Quadratic.py", shell=True)
    # os.system("/home/damin/abaqus/Commands/abaqus cae -noGUI Linear2Quadratic.py")
    # Add field output to the quadratic tets
    print('--------------------------------------------------')
    print('Adding field output to the hybrid tets ...')
    print('--------------------------------------------------')
    add_field_output(work_dir)