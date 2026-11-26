#***********************************************************************
# This file is part of OpenMolcas.                                     *
#                                                                      *
# OpenMolcas is free software; you can redistribute it and/or modify   *
# it under the terms of the GNU Lesser General Public License, v. 2.1. *
# OpenMolcas is distributed in the hope that it will be useful, but it *
# is provided "as is" and without any express or implied warranties.   *
# For more details see the full text of the license in the file        *
# LICENSE or in <http://www.gnu.org/licenses/>.                        *
#***********************************************************************

# Stand-ins for the QCMaquis Fortran interface modules, used only when
# OpenMolcas is configured without DMRG (the top-level CMakeLists.txt
# drops this directory when DMRG is ON).

set (sources
     qcmaquis_interface.F90
     qcmaquis_interface_cfg.F90
     qcmaquis_interface_mpssi.F90
     qcmaquis_interface_utility_routines.F90
)

# All of them are used by other directories
set (modfile_list ${sources})

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
