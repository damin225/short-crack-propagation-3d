import sys
import os
import numpy as np
import re


def read_log():
    """Read the log file and return the number of cracks"""
    # Record element quality
    element_quality = []
    # Open the log file
    with open('log_temp.txt', 'r') as f:
        # Read the file line by line
        for line in f:
            # Check if the line contains ****** Worst element quality:
            if '****** Worst element quality:' in line:
                # Extract the element quality
                element_quality.append(float(line.split()[-1]))
    # If the element quality is not recorded, return -1
    if len(element_quality) == 0:
        return -1
    else:
        return element_quality[-1]

def check_mesh():
    # check the existance of REMESHED.geo
    if os.path.isfile('REMESHED.geo'):
        return True
    else:
        return False


def write_log(info):
    """Write the log file"""
    # Open the log file
    with open('log.txt', 'a') as f:
        # Write the file line by line
        f.write(info + '\n')


def read_parameters(file_name ='./Zcrack_dat_parameters.csv') :
    # read Zcrack_dat_parameters.csv with numpy
    data = np.genfromtxt(file_name, delimiter=',', names=True, dtype=None)
    # wrap the data in a list of dictionaries
    if data.size == 1:
        data = [dict(zip(list(data.dtype.names), data.tolist()))]
    else:
        data = [dict(zip(data.dtype.names, row)) for row in data]
    return data


def write_zcracks_dat(data):
    """Write the Zcracks input file"""
    # Write all the parameters to log
    write_log('*****************************************************')
    write_log('Writing zrcaks.dat: the following parameters are used')
    for key, value in data.items():
        write_log('%s: %s' % (key, value))
    write_log('*****************************************************')
    # Open the Zcracks input file
    with open('zcrack.dat', 'w') as f:
        # Write the file line by line
        f.write('%-----------------------------------------------------------  \n')
        f.write('% ZCRACKS data file                                        |  \n')
        f.write('%-----------------------------------------------------------  \n')
        f.write('% General options\n')
        f.write('*editor gedit\n')

        Base_mesh = 'base'
        write_log('Writing zrcaks.dat: the defualt base mesh is *** %s ***, if you use a different mesh, make sure to change the Base_mesh in write_zracks_dat()' % Base_mesh)
        f.write('*sane_name %s\n' % Base_mesh)

        f.write('*crack_name crack\n')
        f.write('*cracked_name cracked\n')

        if data['Boundaries_refine']:
            f.write('*curvature_refine\n')

        if data['Refine_near_surface']:
            f.write('*surface_refine\n')
        f.write('*gradation %f\n' % data['Gradation'])
        f.write('*min_size %f\n' % data['Min_size'])
        f.write('*max_size %f\n' % data['Max_size'])

        f.write('*nb_iter_remeshing 2\n')
        f.write('% Import options\n')
        f.write('*format zebulon_templated\n')
        f.write('*hotspot_number 1\n')
        f.write('*hotspot_zone_radius 1.000000e+00\n')
        f.write('% Cracks options\n')
        f.write('*crack_surface_id 0\n')
        f.write('*crack_center 0.000000e+00 0.000000e+00 0.000000e+00\n')
        f.write('*crack_normal 0.000000e+00 0.000000e+00 1.000000e+00\n')
        f.write('*crack_radius 1.000000e+00\n')

        # Get the current working directory
        work_dir = os.getcwd()
        # Get the growth step after "crack"
        match = re.search(r"crack(\d+)", work_dir)
        if match:
            growth = match.group(1)
        growth = work_dir.split('crack')[1]
        if data['Refined_crack']:
            crack_surface_name = 'RVE' + growth + '_crack_face_refined.geof'
            write_log('Writing zrcaks.dat: the crack surface is *** %s ***, make sure it exists' %crack_surface_name)
            f.write('*crack_surface_from_file %s \n' %crack_surface_name)
        else:
            crack_surface_name = 'RVE' + growth + '_crack_face.geof'
            write_log('Writing zrcaks.dat: the crack surface is *** %s ***, make sure it exists' %crack_surface_name)
            f.write('*crack_surface_from_file %s \n' %crack_surface_name)
        
        f.write('% Insertion options\n')
        set_to_keep = 'grain1 grain2 grain3 grain4 grain5 grain6 grain7 grain8 grain9 grain10 grain11 grain12 grain13 grain14 grain15 grain16 grain17 grain18 grain19 grain20 grain21 grain22 grain23 grain24 grain25 grain26 grain27 grain28 grain29 grain30 grain31 grain32 grain33 grain34 grain35 grain36 grain37 grain38 grain39 grain40 grain41 grain42 grain43 grain44 grain45 grain46 grain47 grain48 grain49 grain50 grain51 grain52 grain53 grain54 grain55 grain56 grain57 grain58 grain59 grain60 grain61 grain62 grain63 grain64 grain65 grain66 grain67 grain68 grain69 grain70 grain71 grain72 grain73 grain74 grain75'
        # set_to_keep = 'grain1 grain2'
        write_log('Writing zrcaks.dat: the set to keep is *** %s ***' %set_to_keep)
        f.write('*elset_names %s\n' % set_to_keep)
        f.write('*elset_radius %f\n' % data['Elset_radius'])
        f.write('*thickness 1 -1.000000e+00\n')
        f.write('*extract_elset\n')
        f.write('*frozen_elset\n')
        f.write('*nb_hexa 4\n')
        f.write('*th_hexa 8\n')
        f.write('*nc_hexa 3\n')
        f.write('*dr_hexa -1.000000e+00\n')
        f.write('*quadratic_options 0\n')
        f.write('*meshcleaner\n')

        if not data['Apply_contact_correction']:
            f.write('*no_contact_correction\n')

        f.write('*no_quarter_nodes\n')

        if data['Refine_before_insert']:
            f.write('*refine_before_insert\n')
        
        f.write('% SIF options\n')
        f.write('*nb_front_nodes 15\n')
        f.write('% Propagation options\n')
        f.write('*max_advance 1.000000e-02\n')
        f.write('*front_ini_length 5.000000e-01\n')
        f.write('*nb_output_points 15\n')
        f.write('*nb_cycles 32\n')
        f.write('*fatigue_cycle 0.000000e+00 2.000000e+00\n')
        f.write('*propag_model paris_std\n')
        f.write('*fact_nc 1.000000e+00\n')

        f.write('*nb_element_layers 2\n')
        f.write('*constant_density 0.000000e+00\n')
        f.write('*max_kink_angle 1.200000e+02\n')
        f.write('*filtering 1.000000e-06\n')
        f.write('*lip_fuse 1.000000e-05\n')
        f.write('*normal_length 1.000000e-01\n')
        f.write('*extern_step -1.000000e+00\n')
        f.write('*max_fronts 128\n')
        f.write('*max_quality 2.000000e+01\n')
        f.write('*quality_threshold 0.000000e+00\n')
        f.write('*power_func_coef 0.000000e+00\n')
        f.write('*fuse_length -1.500000e+00\n')

        write_log('\n')
            
       
def insert_crack(data):
    # Loop over each data entry in data
    insertion_flag = False
    for i, data_entry in enumerate(data):
        write_log('-------------')
        write_log('Iteration %d' % i)
        write_log('-------------')

        # Write the Zcracks input file
        write_zcracks_dat(data_entry)

        # Run zcracks and save the output to log_temp.txt
        command = 'Zrun -zp batch_zcracks.z7p > log_temp.txt'
        os.system(command)

        # Check element quality
        element_quality = read_log() # This apporach may not be robust enough
        if element_quality <= 100 and element_quality > 0 and check_mesh():
            write_log('Insertion successful, the worst element quality is %f' % element_quality)
            print('Insertion successful, the worst element quality is %f' % element_quality)
            insertion_flag = True
            break
        else:
            if not check_mesh():
                write_log('Insertion failed, REMESHED.geo not found')
            else:
                write_log('Insertion failed, as the worst element quality is %f' % element_quality)
        write_log('\n')
    
    return insertion_flag


def export_mesh(geo_file, geof_file):
    # Open geo2geof.inp
    with open('geo2geof.inp', 'w') as f:
        f.write('****mesher\n')
        f.write('   ***mesh %s\n' % geof_file)
        f.write('    **open %s\n' % geo_file)
        f.write('****return')
    # Run geo2geof
    command = 'Zrun -m geo2geof.inp > log_temp.txt'
    os.system(command)
    write_log('Mesh exported to %s' % geof_file)


if __name__ == '__main__':

    # Read Zcracks input keywords and parameters
    data = read_parameters()

    # Ask the user to enter the folder name
    # folder_names= input("Enter the folder name (without quotes): ")  

    # Get folder names from arguments
    folder_names = sys.argv[1]

    for folder_name in [folder_names]:
        # Warn the user that the default work dir is used
        default_work_dir = '../../mesh_generation/'
        print("Warning: The default work dir %s is used" % default_work_dir)

        # Switch to working directory
        work_dir = os.path.join(default_work_dir, folder_name)
        os.chdir(work_dir)

        # Open a new log file
        print('Warning: The log file for mesh generation is overwritten')
        with open('log.txt', 'w') as f:
            # Get time and date
            import datetime
            now = datetime.datetime.now()
            f.write('Date: %s/%s/%s Time: %s:%s:%s \n' % (now.month, now.day, now.year, now.hour, now.minute, now.second))

        # Insert the crack
        print('Zcracks is running...')
        print('----------------------------------------------------------------')
        insertion_flag = insert_crack(data)
        if not insertion_flag:
            print('Insertion failed')
        print('----------------------------------------------------------------')
        print('Zcracks is finished')

        # If convergence is achieved, save the mesh to file
        if insertion_flag:
            # Get the growth step after "crack"
            match = re.search(r"crack(\d+)", folder_name)
            if match:
                growth = match.group(1)
            growth = folder_name.split('crack')[1]
            geof_file = 'RVE%s.geof' % growth
            export_mesh('REMESHED.geo', geof_file)

        

    



