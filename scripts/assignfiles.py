import os
import subprocess 

fp = open('surfingobs', 'r')
readin = fp.read()
files = readin.split("\n")
fp.close()

nfiles = len(files) 
print(str(nfiles) + ' NDFs read')

for NDF in files:
     print(NDF)
     command = '$STARLINK_DIR/bin/kappa/fitsval NDF=' + NDF + ' keyword=OBJECT'

     object = (subprocess.check_output(command, shell=True)).decode("utf-8")
     object = str(object).rstrip().replace(' ', '_')

     command = '$STARLINK_DIR/bin/kappa/fitsval  NDF=' + NDF + ' keyword=MOLECULE'

     molecule = (subprocess.check_output(command, shell=True)).decode("utf-8")
     molecule = str(molecule).rstrip().replace('-','').replace(' ', '_')
     molecule 

     filelist = 'files_' + molecule + '_' + object + '.list'

     if os.path.exists(filelist):
         access = 'a'
         print('Appending to ' + filelist)

     else:
         access = 'w'
         print('Creating ' + filelist)

     fn = open(filelist, access)
     fn.write(NDF + "\n")
     fn.close()

print('The End')