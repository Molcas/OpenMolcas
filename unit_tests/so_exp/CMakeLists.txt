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

add_unit_test(test_so_exp test_so_exp_mod.F90 test_so_exp.F90)
# the module SO_Dense belongs to the program rasscf, not to libmolcas
target_link_libraries(test_so_exp rasscf)
