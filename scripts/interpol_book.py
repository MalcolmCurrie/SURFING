#!/usr/bin/env python3

import pathlib                            # File path handling
import os
import sys
import glob
import getopt                             # Command-line options


# Get the arguments and parameters.
# =================================

# Set global variables associated with command-line options.
global debug
debug = False
species = "12CO"
method = "fillbad"
global verbose
verbose = False

# Obtain the command-line arguments, if present.
# ----------------------------------------------
argv = sys.argv[1:]
try:
    options, values = getopt.getopt( argv, "dm:s:t:", ["debug", "method=", "species=", "tile="] )
except getopt.GetoptError:
    sys.exit( 'Error getting options. The command line is:\n'  +
              'interpolate_book.py [--debug] [--method] [--species] [--tile]' )

for opt, arg in options:
    if opt in [ "-d", "--debug" ]:
        debug = True
    if opt in [ "-m", "--method" ]:
        method = arg
    if opt in [ "-s", "--species" ]:
        species = arg
    if opt in ( "-t", "--tile" ):
        tile = arg

# Obtain the names of the encapsulated PostScript files.
# ======================================================

if species == "12CO":
    files = [f for f in pathlib.Path().glob("*_03_*.eps")]
elif species == "13CO":
    files = [f for f in pathlib.Path().glob("*_02_*.eps")]
elif species == "C18O":
    files = [f for f in pathlib.Path().glob("*_01_*.eps")]
else:
    sys.exit( 'species must be one of 12CO, 13CO, or C18O.' )

files.sort()

# Form the output LaTex file.
# ---------------------------
filename = "T" + tile + "_" + species + "_" + method + "_interpolation.tex"
with open( filename, 'w' ) as fd:

# Create the LaTex style preamable.
    fd.write( r"\documentclass{article}" + "\n" )
    fd.write( r"\usepackage{graphicx}" + "\n" )
    fd.write( r"\usepackage[bottom=1.5cm,right=0.8cm,left=1.3cm,top=0.5cm]{geometry}" + "\n" )
    fd.write( r"\setlength{\textwidth}{19cm}" + "\n" )
    fd.write( r"\setlength{\marginparwidth}{1pt}" + "\n" )
    fd.write( r"\begin{document}" + "\n\n" )

    i = 0
    for pp in files:
        epsf = str( pp )
        if epsf.startswith( "la" ):
            print( "File " + str( i ) + ": " + epsf + "\n" )
            lepsf = epsf
            fd.write( r"\begin{figure}" + "\n" )
            fd.write( r"\begin{center}" + "\n" )
            fd.write( r"\includegraphics[width=1.0\textwidth]{" + lepsf + "}\n" )
            fd.write( r"\end{center}" + "\n" )
            fd.write( r"\end{figure}" + "\n\n" )

            uepsf = lepsf.replace( "la", "ua" )
            fd.write( r"\begin{figure}" + "\n" )
            fd.write( r"\begin{center}" + "\n" )
            fd.write( r"\includegraphics[width=1.0\textwidth]{" + uepsf + "}\n" )
            fd.write( r"\end{center}" + "\n" )
            fd.write( r"\end{figure}" + "\n" )

# Prevent the "too many floats" if there are more than 16 graphics.
# Here it will display after 8 (for 4 lower and 4 upper).
            i += 1
            if i % 4 == 0:
                fd.write( r"\clearpage" + "\n\n" )
            else:
               fd.write( "\n" )

    fd.write( r"\end{document}" + "\n" )

fd.close()
                 
