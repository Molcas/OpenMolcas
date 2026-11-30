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

# Real interface when BLOCK is enabled, stand-ins otherwise, so that
# callers never need the preprocessor to know whether it is available
if (BLOCK)
  set (sources
       block_densi_rasscf.F90
       blockctl.F90
  )
else ()
  set (sources
       stubs/block_densi_rasscf.F90
       stubs/block_load1pdm.F90
       stubs/block_load2pdm.F90
       stubs/block_load3pdm2f.F90
       stubs/block_tran2pdm.F90
       stubs/block_tran3pdm.F90
       stubs/blockctl.F90
  )
endif ()
# The AS_Solver adapter and its data are always compiled
list (APPEND sources block_data.F90 block_solver.F90)

# Source files defining modules that should be available to other *_util directories
set (modfile_list block_data.F90 block_solver.F90)

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
