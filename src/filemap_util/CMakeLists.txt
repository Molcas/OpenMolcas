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
     prgm_file_groups.F90
     prgm_files.F90
     prgm_getfiletable.F90
)

# Source files defining modules that should be available to other *_util directories
# (and to the program file maps in src/*/*_file_map.F90)
set (modfile_list
     prgm_file_groups.F90
     prgm_files.F90
)

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
