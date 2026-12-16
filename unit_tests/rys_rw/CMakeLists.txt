#***********************************************************************
# This file is part of OpenMolcas.                                     *
#                                                                      *
# OpenMolcas is free software; you can redistribute it and/or modify   *
# it under the terms of the GNU Lesser General Public License, v. 2.1. *
# OpenMolcas is distributed in the hope that it will be useful, but it *
# is provided "as is" and without any express or implied warranties.   *
# For more details see the full text of the license in the file        *
# LICENSE or in <http://www.gnu.org/licenses/>.                        *
#                                                                      *
# Copyright (C) 2026, Roland Lindh                                     *
#***********************************************************************

include(${PROJECT_SOURCE_DIR}/cmake/cmake_helpers.cmake)

add_unit_test(test_rys_rw test_rys_rw_mod.F90 test_rys_rw.F90)

# the tables of roots and weights are read from $MOLCAS/data
set_property(TEST test_rys_rw APPEND PROPERTY ENVIRONMENT "MOLCAS=${PROJECT_BINARY_DIR}")
