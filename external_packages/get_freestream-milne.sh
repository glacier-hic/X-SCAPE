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

# using a commit from the freestream-milne repository that is compatible with the current X-SCAPE version
# glacier-hic/freestream-milne (until 2026-12 jhputschke/freestream-milne), a fork of chunshen1987/freestream-milne: time_step_history
# (e0a21fe, pinned before) plus, on branch music_2d_gpu (12d8421): per-thread spline
# accelerators (the streaming scales with threads), the spline built once per event, and
# the tensor back-end hook that X-SCAPE's FreestreamMilneWrapper uses for <gpu>1
folderName="freestream-milne"
# (2e56ac0) PRINT_SCREEN at run time: quiet unless <FreestreamMilne><verbose> 1;
# (4fd81cd, branch glacier, as glacier's lock) cmake_minimum_required 3.5 for CMake 4
commitHash="4fd81cd500d82612487e7aa3a09569b8591bf205"

git clone https://github.com/glacier-hic/freestream-milne.git -b glacier $folderName
cd $folderName
git checkout $commitHash
