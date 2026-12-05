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

include(${PROJECT_SOURCE_DIR}/cmake/cmake_helpers.cmake)

add_unit_test(test_f12_gg test_f12_gg.F90)

# The Rys tables are opened under their logical names (ABDATA, RYSRW),
# which outside pymolcas resolve relative to the working directory.
set(F12_TEST_RUNDIR ${CMAKE_CURRENT_BINARY_DIR}/run)
file(MAKE_DIRECTORY ${F12_TEST_RUNDIR})
file(CREATE_LINK ${PROJECT_BINARY_DIR}/data/abdata ${F12_TEST_RUNDIR}/ABDATA SYMBOLIC)
file(CREATE_LINK ${PROJECT_BINARY_DIR}/data/rysrw ${F12_TEST_RUNDIR}/RYSRW SYMBOLIC)
set_tests_properties(test_f12_gg PROPERTIES WORKING_DIRECTORY ${F12_TEST_RUNDIR})
