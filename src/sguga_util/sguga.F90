!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!                                                                      *
! Copyright (C) 1994, Per Ake Malmqvist                                *
!               2026, Roland Lindh                                     *
!***********************************************************************

! The interface of the SGUGA library: re-exports the public entities of
! its modules (SGUGA_Core, SGUGA_Tables, SGUGA_Dets, SGUGA_Epq,
! SGUGA_Setup, SGUGA_MatEl, SGUGA_Triplet, SGUGA_Doublet, SGUGA_Cnf,
! SGUGA_Checks).
!#define _TEST_CSFDET_
module SGUGA

use SGUGA_Core, only: CIS, CIStruct, EXS, EXStruct, SG_Box_Free, SG_Box_Gather, SG_Box_Setup, SG_Box_Type, SG_Checks, SG_CSF_Occ, &
                      SG_CSF_StepVec, SG_Free, SG_HPsi_Proc, SG_Init_Light, SG_Level_Ints, SG_Level_Map, SG_Map_CSFs, SG_New_Tag, &
                      SG_No_Reuse, SG_NUM, SG_PHASE, SGCnfList, SGS, SGStruct, State_is_used, StepVec
use SGUGA_Tables, only: MkSgNum, SG_MatEl_Init, SG_Num_Setup
use SGUGA_Dets, only: generate_detspin, generate_twos, sg_csfdet
#ifdef _TEST_CSFDET_
use SGUGA_Dets, only: test_sg_csfdet
#endif
use SGUGA_Epq, only: SG_Epq_Psi, SG_EpqEqp_Diag, SG_Occ_Diag, SG_TRACI
use SGUGA_Setup, only: SG_Free_Group, SG_In_Group, SG_Init, SG_Init_Group, SG_Mk_SDREO
use SGUGA_MatEl, only: SG_MatEl_H
use SGUGA_Triplet, only: CSF_Det_Expand, SG_ap_Psi_Ref, SG_MatEl_Tpq, SG_Same_Graph, SG_Tpq_Pair_Psi, SG_Tpq_Psi, SG_Tpq_Psi_Ref, &
                         SG_Xpq_Psi
use SGUGA_Doublet, only: SG_ap_Psi
use SGUGA_Cnf, only: SG_Block_H, SG_Cnf_Avg_Diag, SG_Cnf_List, SG_Cnf_List_Size, SG_Cnf_Occ, SG_Explicit_Block, SG_Select_Explicit
use SGUGA_Checks, only: SG_Check_ap_Psi, SG_Test_EpqErs_Ref

implicit none
private

public :: CIS, CIStruct, CSF_Det_Expand, EXS, EXStruct, generate_detspin, generate_twos, MkSgNum, SG_ap_Psi, SG_ap_Psi_Ref, &
          SG_Block_H, SG_Box_Free, SG_Box_Gather, SG_Box_Setup, SG_Box_Type, SG_Check_ap_Psi, SG_Checks, SG_Cnf_Avg_Diag, &
          SG_Cnf_List, SG_Cnf_List_Size, SG_Cnf_Occ, SG_CSF_Occ, SG_CSF_StepVec, sg_csfdet, SG_Epq_Psi, SG_EpqEqp_Diag, &
          SG_Explicit_Block, SG_Free, SG_Free_Group, SG_HPsi_Proc, SG_In_Group, SG_Init, SG_Init_Group, SG_Init_Light, &
          SG_Level_Ints, SG_Level_Map, SG_Map_CSFs, SG_MatEl_H, SG_MatEl_Init, SG_MatEl_Tpq, SG_Mk_SDREO, SG_New_Tag, SG_No_Reuse, &
          SG_NUM, SG_Num_Setup, SG_Occ_Diag, SG_PHASE, SG_Same_Graph, SG_Select_Explicit, SG_Test_EpqErs_Ref, SG_Tpq_Pair_Psi, &
          SG_Tpq_Psi, SG_Tpq_Psi_Ref, SG_TRACI, SG_Xpq_Psi, SGCnfList, SGS, SGStruct, State_is_used, StepVec
#ifdef _TEST_CSFDET_
public :: test_sg_csfdet
#endif

end module SGUGA
