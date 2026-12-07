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

# The QCMaquis adapter behind the AS_Solver interface (always compiled), and
# stand-ins for the QCMaquis Fortran interface modules when DMRG is OFF
# (with DMRG ON the real modules come from the QCMaquis build).

set (sources
     qcmaquis_solver.F90
)
if (NOT DMRG)
  list (APPEND sources
        qcmaquis_interface.F90
        qcmaquis_interface_cfg.F90
        qcmaquis_interface_mpssi.F90
        qcmaquis_interface_utility_routines.F90
  )
endif ()

# Source files defining modules that should be available to other *_util directories
set (modfile_list "")

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
