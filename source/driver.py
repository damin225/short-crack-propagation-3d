'''
Copyrights: Damin Xia; Vanderbilt University; 2023

Drive all scripts to automatically grow the crack

Dependencies:
    - Abaqus
    - Zcracks
    - Python 3+
    - numpy
    - scipy
    - trimesh
'''

import os
import datetime
import subprocess
import time
import sys


# Write message to log and print to screen
def log(msg, f, log_only=False):
    f.write(msg + '\n')
    f.flush()
    if not log_only:
        print(msg)


# Main text
def box_msg(msg, indent=1, width=None, title=None):
    """Print message-box with optional title."""
    lines = msg.split('\n')
    space = " " * indent
    if not width:
        width = max(map(len, lines))
    box = f'╔{"═" * (width + indent * 2)}╗\n'  # upper_border
    if title:
        box += f'║{space}{title:<{width}}{space}║\n'  # title
        box += f'║{space}{"-" * len(title):<{width}}{space}║\n'  # underscore
    box += ''.join([f'║{space}{line:<{width}}{space}║\n' for line in lines])
    box += f'╚{"═" * (width + indent * 2)}╝'  # lower_border
    return box

# Sub text
def border_msg(msg):
    row = len(msg)
    h = ''.join(['+'] + ['=' *row] + ['+'])
    result= h + '\n'"|"+msg+"|"'\n' + h
    return result

# check whether temp.txt exist for every 1 seconds
def check_temp(filepath):
    flag = True
    count = 0
    while flag:
        if count == 0:
            time.sleep(60)
        else:
            time.sleep(1)
        count += 1
        if os.path.exists(filepath):
            files = [file for file in os.listdir(filepath)]
            if 'temp.txt' in files:
                flag = True
            else:
                print('temp.txt does not exist, simulation finished')
                flag = False
                break
    return flag

def allocate_cores(geof_file):
    # Read geof file until **element is reached
    with open(geof_file, 'r') as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        if '**element' in line:
            num_ele = int(lines[i + 1].split(',')[0])
            break
    # Allocate cores based on number of elements
    num_cores = 1 # default
    if num_ele < 150000:
        num_cores = 1
    if num_ele < 300000 and num_ele >= 150000:
        num_cores = 2
    if num_ele < 450000 and num_ele >= 300000:
        num_cores = 3
    if num_ele < 600000 and num_ele >= 450000:
        num_cores = 3
    if num_ele >= 600000:
        num_cores = 3
    print('Total number of elements: %d, total number of cores used: %d' %(num_ele, num_cores))
    return num_cores

def write_run_sh(num_cores):
    # Open run_tension.sh as template
    with open('./run_tension.sh', 'r') as f:
        lines = f.readlines()
    # Write run.sh
    with open('./run.sh', 'w') as f:
        for line in lines:
            if '#$ -pe mpich' in line:
                f.write('#$ -pe mpich %d\n' %num_cores)
            elif 'ABAQUS_ARGS="cpus=1' in line:
                f.write('ABAQUS_ARGS="cpus=%d mp_mode=mpi user=umat.f interactive"\n' %num_cores)
            else:
                f.write(line)
    


if __name__ == '__main__':

    Growth = 0 # inital growth

    # Open log file
    if Growth == 0:
        print('Warning: The log file for the growth is overwritten')
        f = open('log.txt', 'w')
    else:
        f = open('log.txt', 'a')
    # Get time and date
    now = datetime.datetime.now()
    f.write('Date: %s/%s/%s Time: %s:%s:%s \n' % (now.month, now.day, now.year, now.hour, now.minute, now.second))


    # Check template folders
    if Growth == 0:
        log(box_msg('Checking template folders...'), f)
        if not os.path.exists('../input_clean'):
            log('Template folder input_clean/ does not exist, exit', f)
            exit()
        if not os.path.exists('../mesh_generation/'):
            log('Template folder mesh_generation/ does not exist, exit', f)
            exit()
        if not os.path.exists('../mesh_generation/msh_files_clean'):
            log('Template folder mesh_generation/msh_files_clean does not exist, exit', f)
            exit()
        log('Template folders checked', f)

    # Grow the crack
    while Growth <= 15:
        if Growth >= 0:
            # Preparations
            log(box_msg('Growing cracks: Growth = %d'%Growth), f)
            # mkdir crack+growth
            log('Creating crack%d folder for simulation...' % Growth, f)
            os.system('mkdir ../crack%d' % Growth)
            # cp ../input_clean to ../crack+growth
            log('Copying input_clean to crack%d...' % Growth, f)
            os.system('cp ../input_clean/* ../crack%d' % Growth)
            # mkdir ../mesh_generation/crack+growth
            log('Creating crack%d folder for mesh generation...' % Growth, f)
            os.system('mkdir ../mesh_generation/crack%d' % Growth)
            # cp ../mesh_generation/msh_files_clean to ../mesh_generation/crack+growth
            log('Copying msh_files_clean to crack%d...' % Growth, f)
            os.system('cp -r ../mesh_generation/msh_files_clean/* ../mesh_generation/crack%d' % Growth)

            # Insert cracks through Zcracks
            # cd MeshGeneration
            log('cd to ./MeshGeneration', f)
            os.chdir('./MeshGeneration')
            # If growth > 0, then copy the crack file from previous growth
            if Growth > 0:
                log('Copying RVE%d_crack_face.geof and RVE%d_crack_face_refined.geof to ../../mesh_generation/crack%d folder...' % (Growth, Growth, Growth), f)
                os.system('cp ../../crack%d/RVE%d_crack_face.geof ../../mesh_generation/crack%d' % (Growth-1, Growth, Growth))
                os.system('cp ../../crack%d/RVE%d_crack_face_refined.geof ../../mesh_generation/crack%d' % (Growth-1, Growth, Growth))
            # run driver_zcracks with arguments
            log(border_msg('Inserting cracks through zcracks...'), f)
            python_command = "python driver_zcracks.py " + 'crack%d' % Growth
            log('Running: %s' % python_command, f)
            os.system(python_command)
            log('Please check the log file in the crack%d folder for Zcracks information' % Growth, f, log_only=True)

            # Generate Abaqus input file
            # cp RVE+Growth.geof to ../../crack+growth folder
            log('Copying RVE%d.geof to ../../crack%d folder...' % (Growth, Growth), f)
            os.system('cp ../../mesh_generation/crack%d/RVE%d.geof ../../crack%d' % (Growth, Growth, Growth))
            # cd ../Preprocessing
            log('cd to ../Preprocessing', f)
            os.chdir('../Preprocessing')
            # run GenerateInput.py with arguments
            log(border_msg('Generating Abaqus input files ...'), f)
            python_command = "python GenerateInput.py " + 'RVE%d.geof' % Growth + ' ../../crack%d' % Growth
            log('Running: %s' % python_command, f)
            os.system(python_command)

            # Determine CTD position
            log(border_msg('Determining CTD position ...'), f)
            # run DetermineCTDPosition.py with arguments
            python_command = "python DetermineCTDPosition.py " + 'RVE%d.geof' % Growth + ' ../../crack%d' % Growth
            log('Running: %s' % python_command, f)
            os.system(python_command)

            # cd ../../crack+growth
            log('cd to ../../crack%d' % Growth, f)
            os.chdir('../../crack%d' % Growth)
            # Determine number of cores
            num_cores = allocate_cores('RVE%d.geof' % Growth)
            write_run_sh(num_cores)
            # Submit the job to abaqus
            log(border_msg('Submitting job tension_quadratic to Abaqus ...'), f)
            # run abaqus with arguments
            command = 'qsub -l h=node013 -cwd run.sh'
            log('Running: %s' % command, f)
            subprocess.call(command, shell=True)
            # check whether the job is done through the indicator file temp.txt
            flag = check_temp('./')
        # else:
        #     flag = False
        #     os.chdir('../crack0')

            if not flag:
                log('Simulation finished', f)
                # Computing growth
                log(border_msg('Computing crack growth by accessing the odb file ...'), f)
                # cd to ../source/AccessODB
                log('cd to ../source/AccessODB', f)
                os.chdir('../source/AccessODB')
                # run PropagateCrack.py with arguments
                python_command = "/cm/shared/apps/SIMULIA/var/Commands/abq2020 python PropagateCrack.py " + ' ../../crack%d' % Growth
                log('Running: %s' % python_command, f)
                os.system(python_command)
        else:
            os.chdir('./AccessODB')

        # Post processing
        log(border_msg('Grow the crack through post-processing ...'), f)
        # cd to ../Postprocessing
        log('cd to ../Postprocessing', f)
        os.chdir('../Postprocessing')
        python_command = "python driver_growth.py " + 'RVE%d.geof' % Growth + ' ../../crack%d' % Growth
        log('Running: %s' % python_command, f)
        os.system(python_command)

        # Rename the crack files with one more growth
        log('cd to ../../crack%d'% Growth, f)
        os.chdir('../../crack%d' % Growth)
        log(border_msg('Renaming crack files ...'), f)
        os.system('mv RVE%d_crack_face.geof RVE%d_crack_face.geof' % (Growth, Growth+1))
        os.system('mv RVE%d_crack_face_refined.geof RVE%d_crack_face_refined.geof' % (Growth, Growth+1))

        # cd back to the main folder
        log('cd back to the main folder', f)
        os.chdir('../source')

        Growth += 1
