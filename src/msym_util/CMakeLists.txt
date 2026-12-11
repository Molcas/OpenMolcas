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
     fmsym_create_context.F90
     fmsym_find_symmetry.F90
     fmsym_generate_orbital_subspaces.F90
     fmsym_release_context.F90
     fmsym_set_ele_orb.F90
     fmsym_set_elements.F90
     fmsym_symmetrize_molecule.F90
     fmsym_symmetrize_orb_file.F90
     fmsym_symmetrize_orbitals.F90
     msymc.c
)

# Source files defining modules that should be available to other *_util directories
set (modfile_list "")

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
