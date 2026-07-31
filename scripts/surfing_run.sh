#!/bin/bash
#+
#  Name:
#     surfing_run.sh

#  Purpose:
#     Reduce SURFING observations

#  Language:
#     Bash shell

#  Invocation:
#     surfing_run.sh species region [tile] [debug]

#  Description:
#     This sets up a SURFING reduction, processes the data for the given
#     target (including tile name), renames the final products and removes
#     unwanted files.

#  Arguments:
#     species
#        The spectral-line species: C18O or 13CO or 12CO (aka CO) ["13CO"].
#     region
#        The name of the star-forming region
#     tile
#        The tile number.  0 means there is no tiling. [0]
#     debug
#        If true, run oracdr debug mode.  It defaults to false if 
#        supplied value is not 1 (true) or 0 (false).  [0]
#     -bad
#        If supplied, it is a colon-separated list of bad receptors.

#  Examples:
#     surfing_run.sh 13CO NGC1333 3 
#        Produces reduced 13CO products for NGC 1333 Tile 3.
#     surfing_run.sh C18O IC5146 4 1 -bad NU1U
#        Produces reduced C18O products for IC 5146 Tile4 with
#        debugging.  Receptor NU1U is excluded from the reductions.

#  Prior Requirements:
#     The following environment variables should be assigned.  They
#     should define the paths to the directories where the various
#     files needed by the script are located.
#        ORAC_PRIMITIVE_DIR
#           The extra primitives that deal with the standing waves
#        ORAC_START
#           The name and path to a script, that defines the ORAC-DR
#           startup definitions.  It specifically defines the environment
#           variable STARLINK_DIR, and sets up Starlink commands.  While
#           there can be additional definitions, the essential ones are
#           created with the following commands in bash.
#              export STARLINK_DIR=/path/to/your/starlink_installation
#              source $STARLINK_DIR/etc/profile
#
#           Here are equivalent commands for C-shell.
#              setenv STARLINK_DIR /path/to/your/starlink_installation
#              source $STARLINK_DIR/etc/login
#              source $STARLINK_DIR/etc/cshrc
#        SURFING_FILELISTS
#           These are text files containing the lists of the raw
#           time-series NDFs to reduce, one file per line.  These
#           should be chronological order.
#        SURFING_RECPARS
#           Text files containing the recipe-parameter assignments.

#  Notes:
#     -  It uses a stable build to get recent fixes yet offer stability if 
#     /stardev is rebuilt.
#     -  The recipes parameters come from the file
#     $SURFING_RECPARS/recpars_{species}_{region}_$T{tile}.ini
#     or $SURFING_RECPARS/recpars_{species}_{region}.ini if tile is 0,
#     substituting the supplied region, species, and tile tokens, provided a
#     region-specific set is available.  Otherwise parameters are taken from
#     the generic recpars_SURFING.ini.  An example is
#     $SURFING_RECPARS/recpars_13CO_L1495_T3.ini.
#     -  Lists of the files to process in each region are stored in files of
#     the form $SURFING_FILELISTS/files_{species}_{region}.list or
#     $SURFING_FILELISTS/files_{species}_{region}_T{tile}.list,
#     depending on whether there are tiles within the region, and where the
#     tokens are the same as for the recipe-parameter files.  The equivalent
#     example for 13CO is $SURFING_FILELISTS/files_13CO_L1495_T3.list
#     -  The -bad value is not validated.

#  Output:
#     The final NDF products have the prefix SURFING_<S>_<R>_<T>_
#     where S is he species, R is the region and T is the tile number.
#     but the <T>_ is omitted if there are no tiles.  For instance the name
#     prefix for the first example above would be "SURFING_C18O_NGC1333_T3_".
#     The NDF products are:
#     -  the reduced spectral cube, which has suffix CUBE;
#     -  an integ (zero-order moment) collapsed image with an INTEG suffix;
#     -  a noise image having a NOISE suffix;
#     -  a 0.0833 km/s velocity rebinned cube with suffix CUBE_REBIN
#        (C18O only); and
#     -  the average spectrum having the SPECTRUM suffix.
#
#     The following non-NDFs are created too:
#     -  the quality-assurance log with suffix log.qa;
#     -  the index of bad receptors found during QA checks, if one is
#        created, with suffix bad_receptors_qa;
#     -  the 256-pixel representative image with suffix rimg_256.png; and
#     -  the 256-pixel plot of the representative spectrum having suffix 
#        rsp_256.png.
#     These have the same prefix as the NDFs.
#
#     There are individual-observation spectral cubes formed before
#     standing-wave removal.  These take the regular naming convention:
#     a<utdate>_<obsnumber>_<subsystem> with an _swcube suffix, e.g.
#     a20240601_00030_03_swcube001.

#  Deficiencies:
#     - Does not exit cleanly if the pipeline fails.

#  Copyright:
#     Copyright (C) 2022-2026 Science and Technology Facilities Council.
#     All Rights Reserved.

#  Licence:
#     This program is free software; you can redistribute it and/or
#     modify it under the terms of the GNU General Public License as
#     published by the Free Software Foundation; either Version 2 of
#     the License, or (at your option) any later version.
#
#     This program is distributed in the hope that it will be
#     useful, but WITHOUT ANY WARRANTY; without even the implied
#     warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
#     PURPOSE. See the GNU General Public License for more details.
#
#     You should have received a copy of the GNU General Public License
#     along with this program; if not, write to the Free Software
#     Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
#     02110-1301, USA.

#  Authors:
#     MJC: Malcolm J. Currie (RALSpace)
#     {enter_new_authors_here}

#  History:
#     2025 December 18 (MJC):
#        Original version converted from C-shell version, based upon chimps_run.
#     2026 July 30 (MJC):
#        Retain _swcube _NDFs.
#     {enter_further_changes_here}
#-

# Load the Starlink software.
# ===========================

# Define STARLINK_DIR, and Starlink commands using a script.
source $ORAC_START

# Obtain argument values.
# =======================

# Initialize shell variables.
tile=0
species="C18O"
oracdr_debug=0

# Check sufficient arguments have been supplied.
if (( $# < 2 )); then
    echo "Usage: surfing_run.sh species region [tile] [debug] [-bad bad_receptor]"
    exit 1
fi

# Positional arguments
species=$1
shift
region=$1
shift
# Obtain optional tile.
if (( $# > 0 )); then
    tile=$1
    shift
fi

# Obtain optional debug flag.
if (( $# > 0 )); then
    oracdr_debug=$1
    if [[ $oracdr_debug != 1 && $oracdr_debug != 0 ]]; then
        oracdr_debug=0
    fi
    shift
fi

# Obtain keyword arguments (only -bad is recognised).
bad_receptor="index"
while (( $# > 0 )); do
    case "$1" in
        -bad)
            shift
            bad_receptor="${1}:index"
            shift
            ;;
        *)

# Swallow any other stray arguments/
            shift
            ;;
    esac
done

# Extract information from the file list.
# =======================================

# Find the file list.
# -------------------
#
# This assumes that is a subdirectory called filelists that contains
# plain-text files listing the paths of the raw data files for each
# target, spectral line, and optionally tile number.  These should be
# in ascending chronological order.

# Set the following paths SURFING and ${SURFING}/filelists to the
# equivalent directories for your setup.
SURFING=/surveys/surfing
if (( tile == 0 )); then
    flist="${SURFING_FILELISTS}/files_${species}_${region}.list"
else
    flist="${SURFING_FILELISTS}/files_${species}_${region}_T${tile}.list"
fi

# Check that the file exists.
if [[ ! -e $flist ]]; then
    if (( tile == 0 )); then
        echo "Unable to find file list of observations for ${region}."
    else
        echo "Unable to find file list of observations for ${region}_T${tile}."
    fi
    echo "$flist does not exist"
    exit 1
fi

# Locate the recipe parameter file. 
# ---------------------------------

# Some regions require special velocity limits or varying parameters
# from tile to tile.  Look to see if there is a tile-specific set of
# recipe parameters, otherwise use the set for the region.  The following
# code assumes that is a subdirectory called recpars that contains
# plain-text files listing the recipe-parameter assignments for each
# target, spectral line, and optionally, tile number.
recpar="${SURFING_RECPARS}/recpars_${species}_${region}_T${tile}.ini"
if [[ ! -e $recpar ]]; then
    recpar="${SURFING_RECPARS}/recpars_${species}_${region}.ini"
fi
if [[ ! -e $recpar ]]; then
    recpar="${SURFING_RECPARS}/recpars/recpars_SURFING.ini"
fi

# Extract the UT date and observation number.
# -------------------------------------------

# These are extracted from the first line in the file list.
# Combined these will form the name of the group, since the list
# is ordered by date then observation number.
first_line=$(head -n 1 "$flist")
raw=$(basename "$first_line")
utdate=${raw:1:8}
obsstring=${raw:10:5}

# Also extract the subsystem and convert the observation number
# to an integer to lose the leading zeroes. 
subsys=${raw:17:1}
shopt -s extglob
obsnum=${obsstring##+(0)}

# Remove old files.
# =================

# Do not want the old QA log as want to save just the results for the
# upcoming processing.  Likewise determine bad receptors afresh, not
# from an old index.
\rm -f log.qa index.bad_receptors_qa

# Run the ORAC-DR pipeline.
# ==========================

# First initialise the oracdr command and associated environment
# variables.
oracdr_acsis $utdate

# Find the path to the oracdr command.
od=`alias -p | grep oracdr=`
odl=${#od}
endod=$(( odl - 15 ))
odf=${od:14:$endod}

# The location of the development primitives is specified by
# standard environment variable ORAC_PRIMITIVE_DIR.

oracdr_cmd="$odf -files $flist -nodisplay -log f -recpars $recpar -calib bad_receptors=${bad_receptor} -onegroup REDUCE_SCIENCE_NARROWLINE"
if (( oracdr_debug == 1 )); then
    oracdr_cmd+=" -debug -verbose"
fi

# Now run the pipeline using the defined oracdr command line.
echo "Running ORAC‑DR with the following command:"
echo "$oracdr_cmd"
$oracdr_cmd

# Build prefix strings for renaming.
# ----------------------------------

# Replace the decimal points with 'p', as some applications will
# think the point indicates a structure within an NDF (HDS) file.
region_p=${region//./p}   # replace '.' with 'p'

group_prefix="ga${utdate}_${obsnum}_${subsys}_"
if (( tile == 0 )); then
    final_prefix="SURFING_${species}_${region_p}_"
else
    final_prefix="SURFING_${species}_${region_p}_T${tile}_"
fi

# Rename key products.
# ====================

# This is a helper script that renames a file provided it exists.
# ---------------------------------------------------------------
rename_if_exists() {
    local src=$1 dst=$2 descr=$3
    if [[ -e $src ]]; then
        mv "$src" "$dst"
        echo "Created $descr $dst"
    else
        echo "Unable to make $dst as $src does not exist."
    fi
}

# 1. Reduced cube
rename_if_exists "${group_prefix}reduced001.sdf" "${final_prefix}CUBE.sdf" "reduced cube"

# 2. Rebinned cube (C18O only)
if [[ $species == "C18O" ]]; then
    rename_if_exists "${group_prefix}0p08bin001.sdf" "${final_prefix}CUBE_REBIN.sdf" "rebinned cube"
fi

# 3. Integrated map
rename_if_exists "${group_prefix}integ.sdf" "${final_prefix}INTEG.sdf" "integrated image"

# 4. Thumbnails for the representative image and spectrum
src_rimg="${group_prefix}rimg_256.png"
dst_rimg="${final_prefix}rimg_256.png"
if [[ -e $src_rimg ]]; then
    mv "$src_rimg" "$dst_rimg"
    echo "Created thumbnail $dst_rimg"
else
    echo "Missing expected thumbnail $src_rimg"
fi

src_rsp="${group_prefix}rsp_256.png"
dst_rsp="${final_prefix}rsp_256.png"
if [[ -e $src_rsp ]]; then
    mv "$src_rsp" "$dst_rsp"
    echo "Created thumbnail $dst_rsp"
else
    echo "Missing expected thumbnail $src_rsp"
fi

# 5. Average spectrum
if [[ $species == "C18O" ]]; then
    input_cube="${final_prefix}CUBE_REBIN.sdf"
else
    input_cube="${final_prefix}CUBE.sdf"
fi
if [[ ! -e $input_cube ]]; then
    echo "ERROR: Input cube $input_cube not found for spectrum generation."
    exit 1
fi
mean_spectrum="${final_prefix}SPECTRUM"
echo "Running KAPPA manic to create average spectrum $mean_spectrum."
"$KAPPA_DIR/manic" in="$input_cube" out="$mean_spectrum" axes=3

# 6. Noise map
rename_if_exists "${group_prefix}noise.sdf" "${final_prefix}NOISE.sdf" "noise map"

# 7. ORAC‑DR log file
latest_log=$(ls -1t .oracdr* 2>/dev/null | head -n1)
if [[ -n $latest_log ]]; then
    mv "$latest_log" "${final_prefix}oracdr.log"
    echo "Created ORAC‑DR ${final_prefix}oracdr.log"
else
    echo "Warning: No .oracdr* log file found."
fi

# 8. QA bad‑receptor index
if [[ -e index.bad_receptors_qa ]]; then
    mv index.bad_receptors_qa "${final_prefix}bad_receptors_qa"
    echo "Created QA bad receptors index ${final_prefix}bad_receptors_qa"
fi

# 9. QA log
if [[ -e log.qa ]]; then
    mv log.qa "${final_prefix}log.qa"
    echo "Created quality‑assurance log ${final_prefix}log.qa"
fi

# Remove unwanted files.
# ======================

# Observations files
# ------------------
nlines=$(wc -l < "$flist")
old_prefix=""

for (( count=1; count<=nlines; count++ )); do
    obs_line=$(sed -n "${count}p" "$flist")
    obs_prefix=$(basename "$obs_line")
    obs_prefix=${obs_prefix:0:19}

    if [[ "$obs_prefix" != "$old_prefix" ]]; then
        # Patterns to delete for this observation
        patterns=(
            "${obs_prefix}_cube*.sdf"
            "${obs_prefix}integ.sdf"
            "${obs_prefix}iwc.sdf"
            "${obs_prefix}reduced*.sdf"
            "${obs_prefix}rimg.sdf"
            "${obs_prefix}rimg_64.png"
            "${obs_prefix}rms??.sdf"
            "${obs_prefix}rvr00?.sdf"
            "${obs_prefix}rsp.sdf"
            "${obs_prefix}rsp*.png"
            "${obs_prefix}sp001.sdf"
            "${obs_prefix}sp001.png"
            "${obs_prefix}spave0*"
            "${obs_prefix}raw0*.sdf"
        )
        for pat in "${patterns[@]}"; do
            rm -f $pat
        done
        echo "Removed unwanted observation files beginning with $obs_prefix."
    fi
    old_prefix=$obs_prefix
done

# Group files
# -----------

# The selection is as I use.  Uncomment the noise, rimg, rsp, and rvr lines below
# if they are not wanted.  Likewise comment any that you wish to retain. 
group_patterns=(
    "${group_prefix}cube*.sdf"
    "${group_prefix}emis.sdf"
    "${group_prefix}iwc.sdf"
    # "${group_prefix}noise.sdf"
    # "${group_prefix}rimg.sdf"
    # "${group_prefix}rimg_1024.png"
    "${group_prefix}rimg_64.png"
    "${group_prefix}rms??.sdf"
    # "${group_prefix}rsp*.png"
    "${group_prefix}rsp.sdf"
    # "${group_prefix}rvr0*.sdf"
    "${group_prefix}sp001.sdf"
)

for pat in "${group_patterns[@]}"; do
    rm -f $pat
done
echo "Removed unwanted group files beginning with ${group_prefix}."

echo -e "\nProcessing complete.\n"
