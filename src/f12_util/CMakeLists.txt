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
# F12 / Gaussian-geminal two-electron integrals (private development).

set (sources
     f12_cabs.F90
     f12_df.F90
     f12_eval_all.F90
     f12_gemblocks.F90
     f12_hooks.F90
     f12_kernel_data.F90
     f12_mos.F90
     f12_mp2f12.F90
     f12_oneel.F90
     f12_r2_ef.F90
     f12_roots_weights.F90
     f12_rpack.F90
     f12_sf2r12.F90
     f12_so_blocks.F90
     f12_transform.F90
     f12_union.F90
     rys_f12.F90
)

# Source files defining modules that should be available to other *_util directories
set (modfile_list
     f12_cabs.F90
     f12_df.F90
     f12_hooks.F90
     f12_kernel_data.F90
     f12_mos.F90
     f12_mp2f12.F90
     f12_oneel.F90
     f12_roots_weights.F90
     f12_rpack.F90
     f12_sf2r12.F90
     f12_so_blocks.F90
     f12_transform.F90
     f12_union.F90
)

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
