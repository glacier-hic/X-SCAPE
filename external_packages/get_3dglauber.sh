#!/usr/bin/env bash

###############################################################################
# Copyright (c) The JETSCAPE Collaboration, 2018
#
# For the list of contributors see AUTHORS.
#
# Report issues at https://github.com/JETSCAPE/JETSCAPE/issues
#
# or via email to bugs.jetscape@gmail.com
#
# Distributed under the GNU General Public License 3.0 (GPLv3 or later).
# See COPYING for details.
##############################################################################

folderName="3dMCGlauber"
# glacier-hic/3dMCGlauber (until 2026-12 jhputschke/3dMCGlauber), a fork of chunshen1987/3dMCGlauber: the JETSCAPE commit
# X-SCAPE used before (71116fe) plus a cap on the draws for the target's hard-quark
# position, which could loop forever with ISR (~1 in 500-1300 O+O events);
# upstream PR chunshen1987/3dMCGlauber#7; with the hard pair's string veto switch
# (1e7402a) and the bundled LHAPDF's build fixes (glacier-hic/3dMCGlauber #1-#3:
# conda-forge's GCC 14, Apple Silicon in conda, BSD sed, curl without wget, Metropolis.e
# linked against the bundled LHAPDF). The same physics code as 1e7402a; glacier's lock
# pins this commit too.
commitHash="2d26ca1313e9753b64ef261bd03b16dd0c36676a"
# download the code package
rm -fr $folderName
git clone https://github.com/glacier-hic/3dMCGlauber.git --branch glacier $folderName
cd $folderName
git checkout $commitHash
./get_LHAPDF.sh
