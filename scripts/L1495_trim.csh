#!/bin/csh

# Removes the data beyond the normal tiles due to the telescope tracking
# going awry.  It first sets all pixels beyond the tile boundary, as
# defined in the ARD file, and then reduces the file size by excluding
# outer bad values.

# Edit to set the directory containing the reduced spectral cubes for
# L1495.
setenv S_D /surveys/surfing/reduced/L1495

# Loop over the affected tiles and apply to all species.
foreach t ( 2 3 7 )
   ardmask ardfile=L1495_Tile${t}.ard in=$S_D/SURFING_12CO_L1495_T${t}_CUBE out=$S_D//SURFING_12CO_L1495_T${t}_CUBE_trim inside=f
   ndfcopy $S_D/SURFING_12CO_L1495_T${t}_CUBE_trim out=$S_D/SURFING_12CO_L1495_T${t}_CUBE_noexc trim trimwcs trimbad

   ardmask ardfile=L1495_Tile${t}.ard in=$S_D/SURFING_13CO_L1495_T${t}_CUBE out=$S_D//SURFING_13CO_L1495_T${t}_CUBE_trim inside=f
   ndfcopy $S_D/SURFING_13CO_L1495_T${t}_CUBE_trim out=$S_D/SURFING_13CO_L1495_T${t}_CUBE_noexc trim trimwcs trimbad

   ardmask ardfile=L1495_Tile${t}.ard in=$S_D/SURFING_C18O_L1495_T${t}_CUBE_REBIN out=$S_D//SURFING_C18O_L1495_T${t}_CUBE_REBIN_trim inside=f
   ndfcopy $S_D/SURFING_C18O_L1495_T${t}_CUBE_REBIN_trim out=$S_D/SURFING_C18O_L1495_T${t}_CUBE_REBIN_noexc trim trimwcs trimbad
end