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

# Real interface when CHEMPS2 is enabled, stand-ins otherwise, so that
# callers never need the preprocessor to know whether it is available
if (CHEMPS2)
  set (sources
       chemps2_densi_rasscf.F90
       chemps2_load2pdm.F90
       chemps2_load3pdm.F90
       chemps2_load3pdm_all.F90
       chemps2_tran2pdm.F90
       chemps2_tran3pdm.F90
       chemps2ctl.F90
       group_psi4number.F90
       molpro2psi.F90
  )
else ()
  set (sources
       stubs/chemps2_densi_rasscf.F90
       stubs/chemps2_load2pdm.F90
       stubs/chemps2_load3pdm.F90
       stubs/chemps2_load3pdm_all.F90
       stubs/chemps2_tran2pdm.F90
       stubs/chemps2_tran3pdm.F90
       stubs/chemps2ctl.F90
  )
endif ()
# The AS_Solver adapter and its data are always compiled
list (APPEND sources chemps2_data.F90 chemps2_solver.F90)

# Source files defining modules that should be available to other *_util directories
set (modfile_list chemps2_data.F90 chemps2_solver.F90)

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
