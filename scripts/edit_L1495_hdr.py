#! /usr/bin/env python
import fnmatch
import os
import shutil

def find( pattern, path ):
    result = []
    for root, dirs, files in os.walk( path ):
        for name in files:
            if fnmatch.fnmatch( name, pattern ):
                result.append( os.path.join( root, name ) )
    return result


# Correct the erroneous OBJECT names for L1495 Te3.
fitsmod = '/soft/mjc/stardev/bin/kappa/fitsmod edit=update ' + \
          'keyword=OBJECT value=\\"L1495 Te3\\" position=! comment=\$C ndf='

# Use a text file listing the 12CO (Subsystem 3), as a basis to form
# a list of the NDFs whose metadata is to be fixed.
filelist = '/surveys/surfing/filelists/files_12CO_L1495_T11.list'
with open(filelist, 'r') as file:
     lines = []
     for line in file:
         line = line.strip()
         lines.append(line)

for ndf_12CO in lines:

# Extract the NDF names from the text file.
    print ndf_12CO

# Generate all the NDF names for the six subsystems, two of which have
# subscans.
    ss1_1 = ndf_12CO.replace("_03_", "_01_")
    ss1_2 = ss1_1.replace("_0001.sdf", "_0002.sdf")
    ss2_1 = ndf_12CO.replace("_03_", "_02_")
    ss3_1 = ndf_12CO
    ss4_1 = ndf_12CO.replace("_03_", "_04_")
    ss4_2 = ss4_1.replace("_0001.sdf", "_0002.sdf")
    ss5_1 = ndf_12CO.replace("_03_", "_05_")
    ss6_1 = ndf_12CO.replace("_03_", "_06_")
    ndfs = [ss1_1, ss1_2, ss2_1, ss3_1, ss4_1, ss4_2, ss5_1, ss6_1]
    for filename in ndfs:
        ndf = filename.replace(".sdf", " ")
        command = fitsmod + ndf
        os.system(command)
#        print(command)
