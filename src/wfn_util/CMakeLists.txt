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

# Flags telling which external DMRG/SHCI back-ends are compiled in
if (BLOCK)
  set (MOLCAS_BLOCK_AVAIL ".true.")
else ()
  set (MOLCAS_BLOCK_AVAIL ".false.")
endif ()
if (CHEMPS2)
  set (MOLCAS_CHEMPS2_AVAIL ".true.")
else ()
  set (MOLCAS_CHEMPS2_AVAIL ".false.")
endif ()
if (DICE)
  set (MOLCAS_DICE_AVAIL ".true.")
else ()
  set (MOLCAS_DICE_AVAIL ".false.")
endif ()
if (DMRG)
  set (MOLCAS_QCMAQUIS_AVAIL ".true.")
else ()
  set (MOLCAS_QCMAQUIS_AVAIL ".false.")
endif ()
configure_file (${CMAKE_CURRENT_SOURCE_DIR}/dmrg_backends.F90.in ${CMAKE_CURRENT_BINARY_DIR}/dmrg_backends.F90 @ONLY)

set (sources
     qcmaquis_info.F90
     refwfn.F90
     ${CMAKE_CURRENT_BINARY_DIR}/dmrg_backends.F90
)

# Source files defining modules that should be available to other *_util directories
set (modfile_list
     ${CMAKE_CURRENT_BINARY_DIR}/dmrg_backends.F90
)

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
