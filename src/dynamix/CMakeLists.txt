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

set (sources
     main.F90
     cre_dyn.F90
     dxcoord.F90
     dxenergies.F90
     dxpttableco.F90
     dxpttablewithoutmassforce.F90
     dxrdhbrd.F90
     dxrdin.F90
     dxrdnatomhbrd.F90
     dxrdnatomstnd.F90
     dxrdout.F90
     dxrdstnd.F90
     dxrdvel.F90
     dxwtvel.F90
     dynamix.F90
     dynamix_globals.F90
     get_nhc.F90
     get_velocity.F90
     getmassdx.F90
     grom.F90
     init_dynamix.F90
     nhcthermo.F90
     project_in_for.F90
     project_in_vel.F90
     project_out_for.F90
     project_out_vel.F90
     put_nhc.F90
     put_velocity.F90
     randomgauss.F90
     rdinp_dynamix.F90
     read_red_output.F90
     readin_dynamix.F90
     velver_first.F90
     velver_second.F90
     verlet_init.F90
     verlet_propag.F90
     write_red_input.F90
)

include (${PROJECT_SOURCE_DIR}/cmake/prog_template.cmake)
