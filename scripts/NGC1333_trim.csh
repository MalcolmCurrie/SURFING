#!/bin/csh
setenv S_D /surveys/surfing/reduced/NGC1333

foreach t ( 1 4
 )
   ardmask ardfile=NGC1333_Tile${t}.ard in=$S_D/SURFING_12CO_NGC1333_T${t}_CUBE out=$S_D//SURFING_12CO_NGC1333_T${t}_CUBE_trim inside=f
   ndfcopy $S_D/SURFING_12CO_NGC1333_T${t}_CUBE_trim out=$S_D/SURFING_12CO_NGC1333_T${t}_CUBE_noexc trim trimwcs trimbad

   ardmask ardfile=NGC1333_Tile${t}.ard in=$S_D/SURFING_13CO_NGC1333_T${t}_CUBE out=$S_D//SURFING_13CO_NGC1333_T${t}_CUBE_trim inside=f
   ndfcopy $S_D/SURFING_13CO_NGC1333_T${t}_CUBE_trim out=$S_D/SURFING_13CO_NGC1333_T${t}_CUBE_noexc trim trimwcs trimbad

   ardmask ardfile=NGC1333_Tile${t}.ard in=$S_D/SURFING_C18O_NGC1333_T${t}_CUBE_REBIN out=$S_D//SURFING_C18O_NGC1333_T${t}_CUBE_REBIN_trim inside=f
   ndfcopy $S_D/SURFING_C18O_NGC1333_T${t}_CUBE_REBIN_trim out=$S_D/SURFING_C18O_NGC1333_T${t}_CUBE_REBIN_noexc trim trimwcs trimbad
end