# Copy crack faces for the purpose of creating gif

import os

# Make a folder for files
os.system('mkdir ../crack_faces')
# Loop over each folder, copy crack faces to ../crack_faces
total_growth = 43
for growth in range(total_growth+1):
    folder_name = '../crack%d' % growth
    file_name = 'RVE%d_crack_face.geof' % (growth+1)
    # copy
    os.system('cp %s/%s ../crack_faces' % (folder_name, file_name))