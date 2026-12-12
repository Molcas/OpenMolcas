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
     cnf2txt.F90
     fsbop.F90
     hshget.F90
     hshini.F90
     hshput.F90
     mkconf.F90
     mkdchs.F90
     mkdysorb.F90
     mkrtdm2.F90
     mktdm2.F90
     mkvertab.F90
     morsann.F90
     morscre.F90
     morsparity.F90
     morspop.F90
     morsspin.F90
     morssymm.F90
     morswrite.F90
     newcnftab.F90
     newfsbtab.F90
     newgastab.F90
     neworbtab.F90
     newsctab.F90
     newsstab.F90
     ngene.F90
     noverm.F90
     nrcnf1.F90
     nrcnf2.F90
     occ2mrs.F90
     orbnam.F90
     overlap_rassi.F90
     prcnftab.F90
     prepsd.F90
     prfsbtab.F90
     prgastab.F90
     primsgm.F90
     prorbtab.F90
     protocsf.F90
     protosd.F90
     protot.F90
     prpcsf.F90
     prpdet.F90
     prptra.F90
     prsctab.F90
     prsstab.F90
     prwvf.F90
     rassi_sd_data.F90
     rassi_sd_free.F90
     rassi_sd_tables.F90
     sd_rows.F90
     sd_tdm1_spin.F90
     sdchs.F90
     sgmop.F90
     spind2.F90
     spind.F90
     srtdm2.F90
     sygtosd.F90
)

# Source files defining modules that should be available to other *_util directories
set (modfile_list sd_rows.F90)

include (${PROJECT_SOURCE_DIR}/cmake/util_template.cmake)
