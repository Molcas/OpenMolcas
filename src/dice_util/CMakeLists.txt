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

# Real interface when DICE is enabled, stand-ins otherwise, so that
# callers never need the preprocessor to know whether it is available
if (DICE)
  set (sources
       dice_densi_rasscf.F90
       dice_load2pdm.F90
       dicectl.F90
       molcas2dice.F90
  )
else ()
  set (sources
       stubs/dice_densi_rasscf.F90
       stubs/dicectl.F90
       stubs/molcas2dice.F90
  )
endif ()
# The AS_Solver adapter and its data are always compiled
list (APPEND sources dice_data.F90 dice_solver.F90)

# Source files defining modules that should be available to other *_util directories
set (modfile_list dice_data.F90 dice_solver.F90)

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
