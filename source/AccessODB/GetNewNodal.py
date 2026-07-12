from odbAccess import openOdb
from abaqusConstants import NODAL

def main(odb_path, output_file_path):
    # Open the ODB file
    odb = openOdb(odb_path)
    
    # Access the nodal coordinates
    nodes = odb.rootAssembly.instances['PART-1-1'].nodes
    
    # Write nodal coordinates to a text file
    with open(output_file_path, 'w') as output_file:
        for node in nodes:
            coordinates = node.coordinates
            output_file.write('{}, {}, {}, {}\n'.format(node.label, coordinates[0], coordinates[1], coordinates[2]))
    
    # Close the ODB file
    odb.close()

if __name__ == "__main__":
    odb_path = 'tension_quadratic.odb'
    output_file_path = 'nodal_coordinates.txt'
    main(odb_path, output_file_path)