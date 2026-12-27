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
     sguga.F90
     sguga_checks.F90
     sguga_cnf.F90
     sguga_core.F90
     sguga_cuda_interface.F90
     sguga_densities.F90
     sguga_dets.F90
     sguga_doublet.F90
     sguga_epq.F90
     sguga_gpu_rec.F90
     sguga_matel.F90
     sguga_print.F90
     sguga_setup.F90
     sguga_sigma.F90
     sguga_sigma_gpu.F90
     sguga_tables.F90
     sguga_transform.F90
     sguga_triplet.F90
)

# the CUDA executor only in builds with CUDA (without the CUDA language a .cu file
# would be the only non-module source here, and Ninja cannot type the target)
if (CUBLAS)
  list (APPEND sources sguga_cuda.cu)
endif ()

# Source files defining modules that should be available to other *_util directories
set (modfile_list
     sguga.F90
     sguga_checks.F90 # dependency from sguga.F90
     sguga_cnf.F90 # dependency from sguga.F90
     sguga_core.F90 # dependency from sguga.F90
     sguga_cuda_interface.F90 # dependency from sguga_core.F90
     sguga_densities.F90
     sguga_dets.F90 # dependency from sguga.F90
     sguga_doublet.F90 # dependency from sguga.F90
     sguga_epq.F90 # dependency from sguga.F90
     sguga_gpu_rec.F90 # dependency from sguga_epq.F90
     sguga_matel.F90 # dependency from sguga.F90
     sguga_print.F90
     sguga_setup.F90 # dependency from sguga.F90
     sguga_sigma.F90
     sguga_sigma_gpu.F90 # dependency from sguga_sigma.F90
     sguga_tables.F90 # dependency from sguga.F90
     sguga_transform.F90
     sguga_triplet.F90 # dependency from sguga.F90
)

# the CUDA executor uses cuBLAS, whose headers need not be next to the CUDA runtime's (NVIDIA HPC SDK)
if (CUBLAS)
  set_source_files_properties (sguga_cuda.cu PROPERTIES INCLUDE_DIRECTORIES "${CUDA_INCLUDE_PATH}")
endif ()

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
