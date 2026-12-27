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
     faroald_citrans.F90
     faroald.F90
     faroald_core.F90
     faroald_cuda_interface.F90
     faroald_ras.F90
     faroald_secquant.F90
)

# the CUDA executor only in builds with CUDA (without the CUDA language a .cu file
# would be the only non-module source here, and Ninja cannot type the target)
if (CUBLAS)
  list (APPEND sources faroald_cuda.cu)
endif ()

# Source files defining modules that should be available to other *_util directories
set (modfile_list
     faroald.F90
     faroald_citrans.F90 # dependency from faroald.F90
     faroald_core.F90 # dependency from faroald.F90
     faroald_cuda_interface.F90 # dependency from faroald_ras.F90
     faroald_ras.F90 # dependency from faroald.F90
     faroald_secquant.F90 # dependency from faroald.F90
)

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
