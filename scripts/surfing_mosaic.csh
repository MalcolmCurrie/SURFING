#!/bin/csh 

#+
#  Name:
#     surfing_mosaic.csh

#  Purpose:
#     Forms a mosaic of a SURFING-observed molecular cloud

#  Language:
#     Unix C-shell

#  Invocation:
#     surfing_mosaic.csh <region> <species>

#  Description:
#     This script runs a single group of SURFING position-position-
#     velocity (PPV) cubes through the PICARD recipe MOSAIC_JCMT_IMAGES
#     to form a mosaic of a SURFING molecular cloud.  Along the way it also 
#     ensures that the mosaic is aligned in the LSRK Standard of Rest.

#  Arguments:
#     <region>  -- The molcecular cloud, for example "IC5146" ["NGC13333"].
#     <species> -- the molecular species: 13CO C18O, or CO . ["13CO"]

#  Prior Requirments:
#     - The SURFING environment variables SURFING_FILELISTS, SURFING_REDUCED,
#     SURFING_SCRIPTS, and SURFING_TILED must be defined and point to the
#     appropriate locations.
#     - $SURFING_FILELISTS should contain the lists of PPV cubes to tile
#     in each mosaic and have names ending "mosaic.txt".
#     - $SURFING_REDUCED should contain the PPV cubes to be mosaicked.
#     - $SURFING_SCRIPTS should contain mosaic.ini, which sets the
#     recipe parameters for the PICARD recipe MOSAIC_JCMT_IMAGES.
#     - $SURFING_TILED is the destination directory for the resultant mosaic.

#   Notes:
#     - No velocity range extracted.

#  Output:
#     All output is created in $SURFING_TILED.
#     - A mosaic for $SURFING_FILELISTS/<species>_<region>_mosaic.txt given
#     the same name except the file extension changes from "txt" to "sdf".
#     For example, 13CO_NGC1333_mosaic.txt would generate a PPV mosaic called
#     13CO_NGC1333_mosaic.sdf.
#     - A PICARD .picard<XXXX> log for each mosaic.

#  Authors:
#     MJC: Malcolm J. Currie (RAL)
#     {enter_new_authors_here}

#  History:
#     2023 September 11 (MJC):
#        Original version derived from majors_mosaic.csh.
#     {enter_further_changes_here}

#-

cd $SURFING_TILED
setenv ORAC_DATA_OUT $SURFING_TILED
kappa >>/dev/null

#  Obtain argument values.
#  =======================

#  Initialize shell variables.
set region = "NGC1333"
set species = "13CO"

#  Process each of the arguments to the script.
if ( $#argv > 0 ) then
   set region = $argv[1]
   shift argv
endif

if ( $#argv > 0 ) then
   set species = $argv[1]
   shift argv
endif

#  Check that there is at most two arguments present.
if ( $#argv > 0 ) then
   echo "Usage:  surfing_mosaic.csh <region> <species>"
   exit
endif

\rm -f alignedlist.txt
set mosaiclist = "$SURFING_FILELISTS/${species}_${region}_mosaic.txt"

# The list of PPV NDFs to combine into which mosaics are given in the
# filelists, such as SURFING_13CO_IC5146_CUBE_REBIN.sdf. 
foreach f ( `cat $mosaiclist` )
   echo $f

# To avoid confusion over the PPV NDFs' origin times, apply trimming and
# alter the alignment Standard of Rest on copied NDFs.  Take care to
# avoid appending suffix used by the PICARD recipe, such as _al.
   set suffix = "_trim"
   ndfcopy in=$SURFING_REDUCED/$f out=$SURFING_TILED/\*$suffix
end

# Create a new list of files to process.
sed -e s/.sdf/${suffix}.sdf/ $mosaiclist > alignedlist.txt

# Although all the SURFING PPV cubes are in LSRK standard of rest, WCSMOSAIC
# by default uses Heliocentric Standard of Rest for alignment.  This SoR
# gives rise to progressively shifted line velocities the further from the
# spatial centre of the first contributing cube a spectrum is located.
wcsattrib ndf=^alignedlist.txt mode=set name=AlignStdOfRest newval=LSRK

# Now form the mosaics also evaluating the EXP_TIME and EFF_TIME arrays.
picard --recpars $SURFING_SCRIPTS/mosaic.ini -log f MOSAIC_JCMT_IMAGES `cat alignedlist.txt`

# Find the name of the mosaic just created.
set mosname = `ls -1t $SURFING_TILED/*_mos.sdf | head -n 1`

# Form output PPV cube name, removing SURFING_FILELISTS's path.
set outname = `echo $mosaiclist:t | sed -e s/.txt/.sdf/`

# Rename the PPV mosaic to the name actually wanted.
mv $mosname $outname

# Tidy up.
rm `cat alignedlist.txt` alignedlist.txt
