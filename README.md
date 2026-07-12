The reduction of the SURFING observations with the U'u instrument has
proved challenging due to the presence of strong standing waves and no
direct measurement possible at the velocities of the emission as it
spans each spatial tile.  Previous software developed for the MAJORS,
which used background regions in scan rows to determine the
standing-wave signal, was initially used, but has proved inadequate.

This repository stores my attempts to estimate the standing waves
across wide (40 to 100 channels) gaps in the spectra in order to
subtract them from the emission spectra.  It includes scripts,
documentation, recipe-parameter files, ARD masking directives and the
associated scripts that apply them, and graphics, each in its own
directory.  Note that it excludes the additional ORAC-DR primitives
needed for the standing-wave removal, which will form part of the
Starlink repository (https://github.com/Starlink/ORAC-DR).

