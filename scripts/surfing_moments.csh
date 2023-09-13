#!/bin/csh 

#+
#  Name:
#    surfing_moments.csh

#  Purpose:
#     Forms a momemnts map of a mosaic of a SURFING molecular cloud

#  Language:
#     Unix C-shell

#  Invocation:
#     surfing_moments.csh <region> <species>

#  Description:
#     This script runs a single group of SURFING position-position-
#     velocity (PPV) cubes through the PICARD recipe CREATE_MOMENTS_MAP
#     to form moments maps mosaic of a SURFING-observed molecular cloud.

#  Arguments:
#     <region>  -- The molcecular cloud, for example "GeminiOB1".
#     <species> -- the molecular species: HCO+ or HCN. ["HCO+"]

#  Prior Requirments:
#     - The SURFING environment variables SURFING_SCRIPTS and SURFING_TILED 
#     must be defined and point to the appropriate locations.
#     - $SURFING_SCRIPTS should contain <region>_mosaic_moments.ini, which 
#     sets the recipe parameters for the PICARD recipe CREATE_MOMENTS_MAP.
#     - $SURFING_TILED is the source directory for the mosaic cubes, and
#     is also the destination directory for the resultant moments maps.

#   Notes:
#     - No velocity range extracted.

#  Output:
#     All output is created in $SURFING_TILED.
#     - Mosaic moments maps $SURFING_TILED/<species>_<region>_mosaic_<moment>,
#     where <moment> is the name of a moment selected in the parameter file.
#     - A PICARD .picard<XXXX> log for each mosaic.

#  Authors:
#     MJC: Malcolm J. Currie (RAL)
#     {enter_new_authors_here}

#  History:
#     2023 September 11 (MJC):
#        Original version derived from majors_moments.csh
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
   echo "Usage:  chimps_mosaic_moments.csh <region> <species>"
   exit
endif

# Derive the name of the mosaic.
set mosaic = $SURFING_TILED/${species}_${region}_mosaic.sdf
set parameters = $SURFING_SCRIPTS/${species}_${region}_mosaic.ini

# Form the mosaics moments maps.
picard --recpars $parameters -log f CREATE_MOMENTS_MAP $mosaic
