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

"""Case designs for the external CASSCF benchmark.

Irrep indices (OpenMolcas order for the generators used here):
  D2h 'X Y Z' : 1 ag 2 b3u(x) 3 b2u(y) 4 b1g 5 b1u(z) 6 b2g 7 b3g 8 au
  C2v 'X Y'   : 1 a1 2 b1(x) 3 b2(y) 4 a2
  C2h 'XY Z'  : 1 ag 2 bu 3 au(z) 4 bg
  Cs  'Z'     : 1 a' 2 a''  (plane xy)      Cs 'Y': plane xz
  D2  'XY YZ' : 1 a 2 b2 3 b1 4 b3
Linear molecules along z; planar C2v / D2h molecules in the yz plane (pi = x); planar C2h / Cs in xy.
occ: list of (irreps, n) = take the n highest occupied SCF orbitals in these irreps (None = any), or
     {'core': {irrep: n}} = everything occupied except the n lowest per irrep.
vir: list of (irreps, n) = the n lowest virtual orbitals in these irreps; 'all' = all virtuals (minimal basis).
tmpl A: ANO-RCC-MB SCF + CASSCF, EXPBAS to the ANO-RCC target basis, CASSCF there (choice in MB);
tmpl B: SCF in the target basis, CASSCF from the canonical orbitals selected per irrep.
sel: symmetry group used for the orbital choice when the run group is lower (C1 copies).
"""
import math
from geom import *

D2H, C2V, C2H, CS, CSY, D2, C1 = 'X Y Z', 'X Y', 'XY Z', 'Z', 'Y', 'XY YZ', ''
PI_D2H = (2, 4, 6, 8)
cases = []

def C(name, cat, system, geo, atoms, group, basis, tmpl, occ, vir, charge=0, spin=1, sym=1, roots=1,
      sel=None, scfq=None, why=''):
    cases.append(dict(name=name, cat=cat, system=system, geo=geo, atoms=atoms, group=group, basis=basis,
                      tmpl=tmpl, occ=occ, vir=vir, charge=charge, spin=spin, sym=sym, roots=roots,
                      sel=sel, scfq=scfq, why=why))

EXP = 'approx. experimental r_e'
IDL = 'idealized (standard bond lengths/angles)'
CORE2 = {'core': {1: 1, 5: 1}}          # 1s of a 2nd-row homonuclear diatomic (D2h)
CORE_AB = {'core': {1: 2}}              # two 1s in C2v
CORE3 = {'core': {1: 3, 5: 3, 2: 1, 3: 1, 6: 1, 7: 1}}   # [Ne] cores of a 3rd-row X2 (D2h)
V_N2 = [((6, 7), 2), ((5,), 1)]
V_AB = [((2,), 1), ((3,), 1), ((1,), 1)]

# ------------------------------------------------------------------ diatomics
C('n2_re', 'diatomic', 'N2 X1Sg+', EXP + ' 1.0977', diat('N', 'N', 1.0977), D2H, 'ANO-S-VDZP', 'A', CORE2, V_N2,
  why='full-valence reference diatomic at equilibrium')
C('n2_1.6', 'bond breaking', 'N2 X1Sg+ stretched', 'r = 1.60', diat('N', 'N', 1.60), D2H, 'cc-pVDZ', 'B', CORE2, V_N2,
  why='triple bond half broken, strong static correlation')
C('n2_2.2', 'bond breaking', 'N2 X1Sg+ stretched', 'r = 2.20', diat('N', 'N', 2.20), D2H, 'ANO-RCC-VTZP', 'A', CORE2,
  'all', why='near-dissociated triple bond, six open electrons')
C('n2_vtzp', 'diatomic', 'N2 X1Sg+', EXP + ' 1.0977', diat('N', 'N', 1.0977), D2H, 'ANO-L-VTZP', 'A',
  [((1,), 1), ((2, 3), 2)], V_N2, why='(6,6) 2p space in a large ANO basis')
C('n2_c1', 'diatomic', 'N2 X1Sg+ (C1 copy)', EXP + ' 1.0977', diat('N', 'N', 1.0977), C1, 'ANO-S-VDZP', 'A', CORE2, V_N2,
  sel=D2H, why='C1 copy of the D2h case: same solution without symmetry blocking')
C('c2_re', 'diatomic', 'C2 X1Sg+', EXP + ' 1.2425', diat('C', 'C', 1.2425), D2H, 'ANO-S-VDZP', 'A', CORE2,
  [((1,), 1), ((5,), 1), ((6, 7), 2)], why='notoriously multiconfigurational ground state')
C('c2_sa3', 'excited states', 'C2 three lowest 1Ag (D2h) states', EXP + ' 1.2425', diat('C', 'C', 1.2425), D2H,
  'ANO-RCC-VDZP', 'A', CORE2, 'all', roots=3, why='SA-3 with near-degenerate Sigma/Delta states')
C('b2_trip', 'open shell', 'B2 X3Sg-', EXP + ' 1.590', diat('B', 'B', 1.590), D2H, 'ANO-RCC-VDZP', 'A', CORE2, 'all',
  spin=3, sym=4, why='triplet with half-filled pi shell')
C('cn_rad', 'open shell', 'CN X2S+', EXP + ' 1.1718', diat('C', 'N', 1.1718), C2V, 'cc-pVDZ', 'B', CORE_AB,
  [((1,), 2), ((2,), 1), ((3,), 1)], spin=2, why='doublet radical, sigma SOMO')
C('co_re', 'diatomic', 'CO X1S+', EXP + ' 1.1283', diat('C', 'O', 1.1283), C2V, 'ANO-S-VDZP', 'A', CORE_AB, V_AB,
  why='heteronuclear full valence')
C('co_2.0', 'bond breaking', 'CO X1S+ stretched', 'r = 2.00', diat('C', 'O', 2.0), C2V, 'ANO-RCC-VDZP', 'A', CORE_AB,
  'all', why='stretched heteronuclear triple bond')
C('o2_trip', 'open shell', 'O2 X3Sg-', EXP + ' 1.2075', diat('O', 'O', 1.2075), D2H, 'cc-pVDZ', 'B', CORE2,
  [((6, 7), 1), ((5,), 1)], spin=3, sym=4, why='triplet ground state')
C('o2_dg_sa2', 'excited states', 'O2 a1Dg / b1Sg+ (two 1Ag states)', EXP + ' 1.2075', diat('O', 'O', 1.2075), D2H,
  'ANO-RCC-VDZP', 'A', CORE2, 'all', roots=2, scfq=2, why='SA-2 singlet states of a pi^2 shell')
C('f2_re', 'diatomic', 'F2 X1Sg+', EXP + ' 1.4119', diat('F', 'F', 1.4119), D2H, 'cc-pVDZ', 'B', [((1,), 1)],
  [((5,), 1)], why='minimal (2,2) sigma/sigma* space, many inactive pairs')
C('no_rad', 'open shell', 'NO X2Pi', EXP + ' 1.1508', diat('N', 'O', 1.1508), C2V, 'cc-pVDZ', 'B', CORE_AB, V_AB,
  spin=2, sym=2, why='doublet Pi radical, one component in symmetry')
C('no_c1_sa2', 'excited states', 'NO X2Pi, both components (C1)', EXP + ' 1.1508', diat('N', 'O', 1.1508), C1,
  'cc-pVDZ', 'B', CORE_AB, V_AB, spin=2, roots=2, sel=C2V, why='C1 copy averaging both degenerate Pi components')
C('p2_re', 'diatomic', 'P2 X1Sg+', EXP + ' 1.8934', diat('P', 'P', 1.8934), D2H, 'ANO-S-VDZP', 'A', CORE3, V_N2,
  why='third-row triple bond')
C('s2_trip', 'open shell', 'S2 X3Sg-', EXP + ' 1.889', diat('S', 'S', 1.889), D2H, 'ANO-RCC-VDZP', 'A', CORE3, 'all',
  spin=3, sym=4, why='third-row triplet')
C('cl2_2.5', 'bond breaking', 'Cl2 stretched', 'r = 2.50', diat('Cl', 'Cl', 2.5), D2H, 'cc-pVDZ', 'B', [((1,), 1)],
  [((5,), 1)], why='stretched third-row single bond, (2,2)')
C('hf_fv', 'diatomic', 'HF X1S+', EXP + ' 0.9168', diat('F', 'H', 0.9168), C2V, 'cc-pVDZ', 'B', {'core': {1: 1}},
  [((1,), 1)], why='full valence (8,5) of a polar bond')
C('hf_2.5', 'bond breaking', 'HF stretched', 'r = 2.50', diat('F', 'H', 2.5), C2V, 'cc-pVDZ', 'B', [((1,), 1)],
  [((1,), 1)], why='heterolytic/homolytic crossover region, (2,2)')
C('lif_re_sa2', 'excited states', 'LiF two lowest 1S+', EXP + ' 1.5639', diat('Li', 'F', 1.5639), C2V, 'cc-pVDZ', 'B',
  [((1,), 1)], [((1,), 1)], roots=2, why='ionic ground state with covalent excited state')
C('lif_6.0_sa2', 'excited states', 'LiF two lowest 1S+ near the avoided crossing', 'r = 6.00',
  diat('Li', 'F', 6.0), C2V, 'ANO-RCC-VDZP', 'A', [((1,), 1)], [((1,), 1)], roots=2,
  why='ionic/covalent avoided crossing region, SA-2')
C('lih_vtz', 'diatomic', 'LiH X1S+', EXP + ' 1.5949', diat('Li', 'H', 1.5949), C2V, 'cc-pVTZ', 'B', [((1,), 1)],
  [((1,), 2), ((2,), 1), ((3,), 1)], why='(2,5) Li 2s2p space, triple-zeta basis')
C('sio_re', 'diatomic', 'SiO X1S+', EXP + ' 1.5097', diat('Si', 'O', 1.5097), C2V, 'ANO-S-VDZP', 'A',
  {'core': {1: 4, 2: 1, 3: 1}}, V_AB, why='second/third-row heteronuclear')
C('cs_re', 'diatomic', 'CS X1S+', EXP + ' 1.5349', diat('C', 'S', 1.5349), C2V, 'ANO-RCC-VDZP', 'A',
  {'core': {1: 4, 2: 1, 3: 1}}, 'all', why='heteronuclear with sulfur')
C('bf_re', 'diatomic', 'BF X1S+', EXP + ' 1.2626', diat('B', 'F', 1.2626), C2V, 'ANO-S-VDZP', 'A', CORE_AB, V_AB,
  why='weakly multiconfigurational, B lone pair')
C('be2', 'diatomic', 'Be2 X1Sg+', 'r = 2.45 (near r_e)', diat('Be', 'Be', 2.45), D2H, 'ANO-S-VDZP', 'A', CORE2,
  [((1,), 1), ((5,), 1), ((2, 3), 2), ((6, 7), 2)], why='weak bond, 2s/2p near degeneracy (4,8)')
C('n2p', 'ion', 'N2+ X2Sg+', EXP + ' 1.116', diat('N', 'N', 1.116), D2H, 'cc-pVDZ', 'B', CORE2, V_N2, charge=1,
  spin=2, why='doublet cation')
C('cop', 'ion', 'CO+ X2S+', EXP + ' 1.115', diat('C', 'O', 1.115), C2V, 'ANO-RCC-VDZP', 'A', CORE_AB, 'all', charge=1,
  spin=2, why='doublet cation, ANO basis')
C('o2m', 'ion', 'O2- X2Pg', EXP + ' 1.35', diat('O', 'O', 1.35), D2H, 'cc-pVDZ', 'B', CORE2,
  [((6, 7), 1), ((5,), 1)], charge=-1, spin=2, sym=6, why='superoxide anion, doublet')
C('cnm', 'ion', 'CN- X1S+', EXP + ' 1.177', diat('C', 'N', 1.177), C2V, 'cc-pVDZ', 'B', CORE_AB, V_AB, charge=-1,
  why='closed-shell anion')
C('nom', 'ion', 'NO- X3S-', 'r = 1.258', diat('N', 'O', 1.258), C2V, 'cc-pVDZ', 'B', CORE_AB,
  [((2, 3), 1), ((1,), 1)], charge=-1, spin=3, sym=4, why='triplet anion (Sigma-: a2)')
C('nop', 'ion', 'NO+ X1S+', EXP + ' 1.063', diat('N', 'O', 1.063), C2V, 'ANO-RCC-VDZP', 'A', CORE_AB, 'all', charge=1,
  why='closed-shell cation, ANO basis')
C('cr2', 'transition metal', 'Cr2 X1Sg+', EXP + ' 1.679', diat('Cr', 'Cr', 1.679), D2H, 'ANO-RCC-VDZP', 'A',
  {'core': {1: 5, 5: 5, 2: 2, 3: 2, 6: 2, 7: 2}},
  [((5,), 3), ((6,), 1), ((7,), 1), ((8,), 1)], why='sextuple bond, 3d4s (12,12): hard case')
TMCORE = {'core': {1: 6, 2: 2, 3: 2}}
TMVIR = [((1,), 3), ((2,), 1), ((3,), 1), ((4,), 1)]
TMOCC = [((1,), 1), ((2,), 1), ((3,), 1)]
C('sco', 'transition metal', 'ScO X2S+', EXP + ' 1.668', diat('Sc', 'O', 1.668), C2V, 'ANO-RCC-VDZP', 'A', TMOCC,
  TMVIR, spin=2, scfq=1, why='3d1 oxide, O 2p + Sc 4s3d (7,9)')
C('tio', 'transition metal', 'TiO X3D', EXP + ' 1.620', diat('Ti', 'O', 1.620), C2V, 'ANO-RCC-VDZP', 'A', TMOCC,
  TMVIR, spin=3, sym=4, scfq=2, why='3d2 oxide, Delta state (a2 component) (8,9)')
C('vo', 'transition metal', 'VO X4S-', EXP + ' 1.589', diat('V', 'O', 1.589), C2V, 'ANO-RCC-VDZP', 'A', TMOCC, TMVIR,
  spin=4, sym=4, scfq=3, why='3d3 oxide, quartet (9,9)')

# ------------------------------------------------------------------ polyatomic bond breaking
H2O_V = [((1,), 1), ((3,), 1)]
C('h2o_fv', 'polyatomic', 'H2O X1A1', EXP + ' 0.9572/104.52', tri_yz('O', 'H', 0.9572, 104.52), C2V, 'ANO-S-VDZP', 'A',
  {'core': {1: 1}}, H2O_V, why='full valence (8,6) water')
C('h2o_1.5', 'bond breaking', 'H2O symmetric stretch 1.5 r_e', 'r = 1.4358/104.52',
  tri_yz('O', 'H', 1.4358, 104.52), C2V, 'ANO-RCC-VDZP', 'A', {'core': {1: 1}}, 'all',
  why='double bond breaking, intermediate')
C('h2o_2.0', 'bond breaking', 'H2O symmetric stretch 2 r_e', 'r = 1.9144/104.52', tri_yz('O', 'H', 1.9144, 104.52),
  C2V, 'cc-pVDZ', 'B', [((1,), 1), ((3,), 1)], H2O_V, why='(4,4) both OH bonds broken')
C('h2o_asym', 'bond breaking', 'H2O one OH at 1.8 A', 'r1 = 0.9572, r2 = 1.80, 104.52',
  tri_xy('O', 'H', 0.9572, 1.80, 104.52), CS, 'cc-pVDZ', 'B', {'core': {1: 1}}, [((1,), 2)],
  why='asymmetric stretch, Cs')
C('h2o_c1', 'polyatomic', 'H2O X1A1 (C1 copy)', EXP + ' 0.9572/104.52', tri_yz('O', 'H', 0.9572, 104.52), C1,
  'ANO-S-VDZP', 'A', {'core': {1: 1}}, H2O_V, sel=C2V, why='C1, Pople basis')
C('nh3_fv', 'polyatomic', 'NH3 X1A1', EXP + ' 1.012/106.7', pyramid('N', 'H', (1.012,) * 3, 106.7), CSY, 'ANO-S-VDZP', 'A', {'core': {1: 1}}, [((1,), 2), ((2,), 1)], why='full valence (8,7) in Cs')
C('nh3_2.0', 'bond breaking', 'NH3 one NH at 2.0 A', 'r = 1.012 (x2), 2.0, HNH 106.7',
  pyramid('N', 'H', (2.0, 1.012, 1.012), 106.7), CSY, 'ANO-RCC-VDZP', 'A', {'core': {1: 1}}, 'all',
  why='single N-H bond breaking')
C('ch4_fv', 'polyatomic', 'CH4 X1A1', EXP + ' 1.087', methane(1.087), D2, 'ANO-S-VDZP', 'A', {'core': {1: 1}},
  [((1,), 1), ((2,), 1), ((3,), 1), ((4,), 1)], why='full valence (8,8) methane in D2')
C('ch4_2.2', 'bond breaking', 'CH4 one CH at 2.2 A', 'r = 1.087 (x3), 2.2', methane_c3v(1.087, 2.2), CSY, 'ANO-S-VDZP', 'A', {'core': {1: 1}}, [((1,), 3), ((2,), 1)], why='C-H dissociation, (8,8)')
C('c2h4_fv', 'polyatomic', 'C2H4 X1Ag', EXP + ' 1.339/1.086/117.6', ethylene_planar(), D2H, 'ANO-RCC-VDZP', 'A',
  CORE2, 'all', why='full valence (12,12) ethylene')
C('c2h4_sp', 'polyatomic', 'C2H4 X1Ag', EXP + ' 1.339/1.086/117.6', ethylene_planar(), D2H, 'ANO-S-VDZP', 'A',
  [((1,), 1), ((2,), 1)], [((6,), 1), ((5,), 1)], why='(4,4) sigma+pi of the C=C bond')
C('c2h4_t90', 'bond breaking', 'C2H4 twisted 90 deg', 'r_e, twist 90', ethylene_twist(twist=90), D2, 'cc-pVDZ', 'B',
  [(None, 1)], [(None, 1)], why='pi bond broken by torsion, (2,2) biradical')
C('c2h4_t45', 'bond breaking', 'C2H4 twisted 45 deg', 'r_e, twist 45', ethylene_twist(twist=45), D2, 'ANO-RCC-VDZP',
  'A', [(None, 1)], [(None, 1)], why='partly twisted pi bond')
C('c2h4_t90_c1sa2', 'excited states', 'C2H4 twisted 90 deg, two lowest singlets (C1)', 'r_e, twist 90',
  ethylene_twist(twist=90), C1, '6-31G*', 'B', [(None, 1)], [(None, 1)], roots=2, sel=D2,
  why='SA-2 over the biradical pair of states')
C('c2h4_t90_trip', 'open shell', 'C2H4 twisted 90 deg triplet (C1)', 'r_e, twist 90', ethylene_twist(twist=90), C1,
  'ANO-RCC-VDZP', 'A', [], [(None, 2)], spin=3, sel=D2, scfq=2, why='triplet biradical')
C('c2h6_2.6', 'bond breaking', 'C2H6 C-C at 2.6 A', 'C-C 2.6, CH3 groups at r_e', ethane(2.6), C2H, 'cc-pVDZ', 'B',
  [((1,), 1)], [((2,), 1)], why='C-C single bond breaking, (2,2)')
C('hcn_fv', 'polyatomic', 'HCN X1S+', EXP + ' 1.065/1.153', lin(('H', -1.065), ('C', 0.0), ('N', 1.153)), C2V,
  'ANO-S-VDZP', 'A', CORE_AB, [((2,), 1), ((3,), 1), ((1,), 2)], why='full valence (10,9) linear triatomic')
C('hcn_1.6', 'bond breaking', 'HCN with C-N at 1.6 A', 'C-H 1.065, C-N 1.6',
  lin(('H', -1.065), ('C', 0.0), ('N', 1.6)), C2V, 'ANO-RCC-VDZP', 'A', CORE_AB, 'all', why='stretched CN triple bond')
C('c2h2_fv', 'polyatomic', 'C2H2 X1Sg+', EXP + ' 1.203/1.063',
  lin(('H', -1.6645), ('C', -0.6015), ('C', 0.6015), ('H', 1.6645)), D2H, 'ANO-RCC-VTZP', 'A', CORE2, 'all',
  why='full valence (10,10) acetylene')
C('co2_pi', 'polyatomic', 'CO2 X1Sg+', EXP + ' 1.162', lin(('O', -1.162), ('C', 0.0), ('O', 1.162)), D2H, 'ANO-S-VDZP',
  'B', [((2,), 1), ((3,), 1), ((6,), 1), ((7,), 1)], [((2,), 1), ((3,), 1)], why='pi space (8,6)')
C('n2o_pi', 'polyatomic', 'N2O X1S+', EXP + ' 1.128/1.184', lin(('N', -1.128), ('N', 0.0), ('O', 1.184)), C2V,
  'cc-pVDZ', 'B', [((2,), 2), ((3,), 2)], [((2,), 1), ((3,), 1)], why='pi space (8,6), heteronuclear')
C('h2s_2.0', 'bond breaking', 'H2S both SH at 2.0 A', 'r = 2.0, HSH 92.1', tri_yz('S', 'H', 2.0, 92.1), C2V, 'ANO-S-VDZP',
  'B', [((1,), 1), ((3,), 1)], H2O_V, why='third-row double bond breaking (4,4)')
C('o3_fv', 'polyatomic', 'O3 X1A1', EXP + ' 1.278/116.8', tri_yz('O', 'O', 1.278, 116.8), C2V, 'ANO-RCC-VTZP', 'A',
  [(None, 6)], 'all', why='ozone (12,9) 2p space, biradical character')
C('o3_22', 'open shell', 'O3 X1A1 (2,2)', EXP + ' 1.278/116.8', tri_yz('O', 'O', 1.278, 116.8), C2V, 'cc-pVDZ', 'B',
  [((4,), 1)], [((2,), 1)], why='ozone two-configuration (a2/b1) biradical')
C('so2_fv', 'polyatomic', 'SO2 X1A1', EXP + ' 1.431/119.3', tri_yz('S', 'O', 1.431, 119.3), C2V, 'ANO-RCC-VDZP', 'A',
  [(None, 6)], 'all', why='(12,9) valence of a third-row analogue of ozone')

# ------------------------------------------------------------------ organic chromophores
def formaldehyde():
    t = math.radians(116.1 / 2)
    return [('C', 0, 0, 0), ('O', 0, 0, 1.205), ('H', 0, 1.111 * math.sin(t), -1.111 * math.cos(t)),
            ('H', 0, -1.111 * math.sin(t), -1.111 * math.cos(t))]
H2CO_O = [((1,), 1), ((2,), 1), ((3,), 1)]
H2CO_V = [((2,), 1), ((1,), 1)]
C('h2co', 'chromophore', 'H2CO X1A1', EXP + ' 1.205/1.111/116.1', formaldehyde(), C2V, 'ANO-S-VDZP', 'A', H2CO_O, H2CO_V,
  why='(6,5) sigma/pi/n of the carbonyl')
C('h2co_npi', 'excited states', 'H2CO 1A2 (n->pi*)', EXP + ' ground state', formaldehyde(), C2V, 'ANO-RCC-VDZP', 'A',
  H2CO_O, H2CO_V, sym=4, why='excited state alone in its own irrep')
C('h2co_trip', 'open shell', 'H2CO 3A2 (n->pi*)', EXP + ' ground state', formaldehyde(), C2V, 'cc-pVDZ', 'B',
  [((2,), 1), ((3,), 1)], [((2,), 1)], spin=3, sym=4, why='triplet n-pi*, (4,3)')
C('h2co_c1sa3', 'excited states', 'H2CO three lowest singlets (C1)', EXP + ' ground state', formaldehyde(), C1,
  'ANO-S-VDZP', 'A', H2CO_O, H2CO_V, roots=3, sel=C2V, why='SA-3 mixing A1/A2/B1 states without symmetry')

def acrolein():
    pos = chain(['C', 'C', 'C', 'O'], [1.345, 1.470, 1.215], [120.4, 123.9])
    hs = add_h2(pos, 0, 1, 1.085) + [add_h(pos, 1, [0, 2], 1.085), add_h(pos, 2, [1, 3], 1.110)]
    return to_xy(center2d(pos + hs))
C('acrolein', 'chromophore', 'acrolein s-trans X1A\'', IDL, acrolein(), CS, 'ANO-S-VDZP', 'A', [((2,), 2), ((1,), 1)],
  [((2,), 2)], why='conjugated enone, pi + n (6,5)')
C('acrolein_npi', 'excited states', 'acrolein s-trans 1A\'\' (n->pi*)', IDL, acrolein(), CS, 'ANO-RCC-VDZP', 'A',
  [((2,), 2), ((1,), 1)], [((2,), 2)], sym=2, why='n-pi* state in Cs')
C('acrolein_sa3', 'excited states', 'acrolein three lowest 1A\' states', IDL, acrolein(), CS, '6-31G*', 'B',
  [((2,), 2)], [((2,), 2)], roots=3, why='SA-3 pi-pi* (4,4)')
PI_C2H = (3, 4)
C('butadiene', 'chromophore', 'trans-1,3-butadiene X1Ag', IDL + ', C=C 1.338 C-C 1.454', polyene(4), C2H, 'cc-pVDZ',
  'B', [(PI_C2H, 2)], [(PI_C2H, 2)], why='prototype polyene (4,4)')
C('butadiene_sa3', 'excited states', 'trans-butadiene three lowest 1Ag', IDL, polyene(4), C2H, 'ANO-RCC-VDZP', 'A',
  [(PI_C2H, 2)], [(PI_C2H, 2)], roots=3, why='SA-3 incl. the dark 2Ag state')
C('butadiene_bu', 'excited states', 'trans-butadiene 1Bu', IDL, polyene(4), C2H, '6-31G*', 'B', [(PI_C2H, 2)],
  [(PI_C2H, 2)], sym=2, why='bright ionic state alone')
C('butadiene_c1sa3', 'excited states', 'trans-butadiene three lowest singlets (C1)', IDL, polyene(4), C1, 'cc-pVDZ',
  'B', [(PI_C2H, 2)], [(PI_C2H, 2)], roots=3, sel=C2H, why='SA-3 mixing Ag and Bu states without symmetry')
C('hexatriene', 'chromophore', 'all-trans-hexatriene X1Ag', IDL, polyene(6), C2H, '6-31G*', 'B', [(PI_C2H, 3)],
  [(PI_C2H, 3)], why='(6,6) polyene')
C('hexatriene_sa2', 'excited states', 'all-trans-hexatriene two lowest 1Ag', IDL, polyene(6), C2H, 'cc-pVDZ', 'B',
  [(PI_C2H, 3)], [(PI_C2H, 3)], roots=2, why='SA-2 with the 2Ag state')
C('octatetraene_sa2', 'excited states', 'all-trans-octatetraene two lowest 1Ag', IDL, polyene(8), C2H, 'cc-pVDZ', 'B',
  [(PI_C2H, 4)], [(PI_C2H, 4)], roots=2, why='(8,8) polyene, 162 basis functions')

def benzene(r=1.397, rh=1.084, drop=()):
    subs = [None if k in drop else ('H', rh) for k in range(6)]
    return hexagon_yz(['C'] * 6, r, subs)
C('benzene', 'chromophore', 'benzene X1A1g', EXP + ' 1.397/1.084', benzene(), D2H, 'cc-pVDZ', 'B', [(PI_D2H, 3)],
  [(PI_D2H, 3)], why='aromatic pi (6,6)')
C('benzene_sa2', 'excited states', 'benzene two lowest 1Ag (D2h)', EXP + ' 1.397/1.084', benzene(), D2H,
  'ANO-RCC-VDZP', 'A', [(PI_D2H, 3)], [(PI_D2H, 3)], roots=2, why='SA-2 within one irrep')
C('benzene_c1sa4', 'excited states', 'benzene four lowest singlets (C1)', EXP + ' 1.397/1.084', benzene(), C1,
  '6-31G*', 'B', [(PI_D2H, 3)], [(PI_D2H, 3)], roots=4, sel=D2H, why='SA-4 over several D6h irreps without symmetry')
def pyridine():
    return hexagon_yz(['N', 'C', 'C', 'C', 'C', 'C'], 1.39, [None] + [('H', 1.08)] * 5)
PI_C2V = (2, 4)
C('pyridine', 'chromophore', 'pyridine X1A1', IDL + ' (regular hexagon 1.39)', pyridine(), C2V, 'cc-pVDZ', 'B',
  [(PI_C2V, 3)], [(PI_C2V, 3)], why='aza-aromatic pi (6,6)')
C('pyridine_n', 'chromophore', 'pyridine X1A1, pi + n', IDL, pyridine(), C2V, 'ANO-RCC-VDZP', 'A',
  [(PI_C2V, 3), ((1,), 1)], [(PI_C2V, 3)], why='(8,7) with the N lone pair')
C('pyridine_c1sa3', 'excited states', 'pyridine three lowest singlets (C1)', IDL, pyridine(), C1, 'cc-pVDZ', 'B',
  [(PI_C2V, 3), ((1,), 1)], [(PI_C2V, 3)], roots=3, sel=C2V, why='n-pi* and pi-pi* mixed, no symmetry')
PYR = ring5_yz('N', 1.370, 1.382, 109.8, 107.7, hx=0.996, h2=1.076, h3=1.077)
FUR = ring5_yz('O', 1.362, 1.361, 106.6, 110.7, h2=1.075, h3=1.077)
THI = ring5_yz('S', 1.714, 1.370, 92.2, 111.5, h2=1.078, h3=1.081)
C('pyrrole', 'chromophore', 'pyrrole X1A1', EXP + ' ring (microwave)', PYR, C2V, 'ANO-S-VDZP', 'B', [(PI_C2V, 3)],
  [(PI_C2V, 2)], why='5-ring aromatic (6,5)')
C('furan', 'chromophore', 'furan X1A1', EXP + ' ring (microwave)', FUR, C2V, 'ANO-RCC-VDZP', 'A', [(PI_C2V, 3)],
  [(PI_C2V, 2)], why='5-ring aromatic (6,5), ANO basis')
C('thiophene', 'chromophore', 'thiophene X1A1', EXP + ' ring (microwave)', THI, C2V, 'cc-pVDZ', 'B', [(PI_C2V, 3)],
  [(PI_C2V, 2)], why='sulfur heterocycle (6,5)')
C('thiophene_c1sa3', 'excited states', 'thiophene three lowest singlets (C1)', EXP + ' ring', THI, C1, '6-31G*', 'B',
  [(PI_C2V, 3)], [(PI_C2V, 2)], roots=3, sel=C2V, why='SA-3 without symmetry')

def uracil():
    els = ['N', 'C', 'N', 'C', 'C', 'C']
    subs = [('H', 1.01), ('O', 1.22), ('H', 1.01), ('O', 1.22), ('H', 1.08), ('H', 1.08)]
    a = hexagon_xy(els, 1.38, subs)
    return [(e, x, y, 0.0) for e, x, y, _ in a]
C('uracil', 'chromophore', 'uracil X1A\'', IDL + ' (regular ring 1.38)', uracil(), CS, 'cc-pVDZ', 'B', [((2,), 5)],
  [((2,), 3)], why='nucleobase pi system (10,8), 132 basis functions')

def glyoxal():
    pos = chain(['O', 'C', 'C', 'O'], [1.208, 1.526, 1.208], [121.2, 121.2])
    m1, m2 = pos[1], pos[2]
    cx, cy = (m1[1] + m2[1]) / 2, (m1[2] + m2[2]) / 2
    pos = [(e, x - cx, y - cy) for e, x, y in pos]
    hs = [add_h(pos, 1, [0, 2], 1.112), add_h(pos, 2, [1, 3], 1.112)]
    return symmetrize_inv(to_xy(pos + hs))
C('glyoxal', 'chromophore', 'trans-glyoxal X1Ag', EXP + ' approx.', glyoxal(), C2H, 'cc-pVDZ', 'B', [(PI_C2H, 2)],
  [(PI_C2H, 2)], why='conjugated dicarbonyl (4,4)')
C('h2o_mb', 'polyatomic', 'H2O X1A1, minimal basis', EXP + ' 0.9572/104.52', tri_yz('O', 'H', 0.9572, 104.52), C2V,
  'ANO-RCC-MB', 'B', {'core': {1: 1}}, [((1,), 1), ((3,), 1)], why='minimal basis: no secondary orbitals')
C('n2_mb', 'diatomic', 'N2 X1Sg+, minimal basis', EXP + ' 1.0977', diat('N', 'N', 1.0977), D2H, 'STO-3G', 'B', CORE2,
  V_N2, why='minimal basis full valence')
# ------------------------------------------------------------------ radicals and open shells
CH2_V = [((2,), 1), ((1,), 1), ((3,), 1)]
C('ch2_trip', 'open shell', 'CH2 X3B1', EXP + ' 1.077/135.5', tri_yz('C', 'H', 1.077, 135.5), C2V, 'cc-pVTZ', 'B',
  {'core': {1: 1}}, CH2_V, spin=3, sym=2, why='triplet carbene, full valence (6,6)')
C('ch2_sing', 'open shell', 'CH2 a1A1', EXP + ' 1.107/102.4', tri_yz('C', 'H', 1.107, 102.4), C2V, 'cc-pVTZ', 'B',
  {'core': {1: 1}}, CH2_V, why='singlet carbene, two-configuration')
C('ch2_sing22', 'open shell', 'CH2 a1A1 (2,2)', EXP + ' 1.107/102.4', tri_yz('C', 'H', 1.107, 102.4), C2V,
  'ANO-L-VTZP', 'B', [((1,), 1)], [((2,), 1)], why='minimal two-configuration space, large basis')
C('sih2', 'open shell', 'SiH2 X1A1', EXP + ' 1.514/92.1', tri_yz('Si', 'H', 1.514, 92.1), C2V, 'ANO-S-VDZP', 'A',
  {'core': {1: 3, 2: 1, 3: 1}}, CH2_V, why='silylene full valence (6,6)')
C('nh_trip', 'open shell', 'NH X3S-', EXP + ' 1.0362', diat('N', 'H', 1.0362), C2V, 'cc-pVTZ', 'B', {'core': {1: 1}},
  [((2, 3), 1), ((1,), 1)], spin=3, sym=4, why='triplet hydride (6,5)')
C('oh_rad', 'open shell', 'OH X2Pi', EXP + ' 0.9697', diat('O', 'H', 0.9697), C2V, 'cc-pVTZ', 'B', {'core': {1: 1}},
  [((2, 3), 1), ((1,), 1)], spin=2, sym=2, why='doublet hydroxyl (7,5)')
C('nh2_rad', 'open shell', 'NH2 X2B1', EXP + ' 1.024/103.3', tri_yz('N', 'H', 1.024, 103.3), C2V, 'ANO-S-VDZP', 'A',
  {'core': {1: 1}}, CH2_V, spin=2, sym=2, why='amidogen radical (7,6)')

def ch3():
    out = [('C', 0, 0, 0)]
    for k in range(3):
        a = math.radians(120 * k)
        out.append(('H', 0, 1.079 * math.sin(a), 1.079 * math.cos(a)))
    return out
C('ch3_rad', 'open shell', 'CH3 X2A2\'\'', EXP + ' 1.079 planar', ch3(), C2V, 'ANO-S-VDZP', 'A', {'core': {1: 1}},
  [((2,), 1), ((1,), 2), ((3,), 1)], spin=2, sym=2, why='planar methyl radical (7,7)')

def allyl():
    t = math.radians(124.6 / 2)
    c1 = (0.0, 1.386 * math.sin(t), -1.386 * math.cos(t))
    pos = [('C', 0.0, 0.0), ('C', c1[1], c1[2]), ('C', -c1[1], c1[2])]
    hs = [add_h(pos, 0, [1, 2], 1.08)] + add_h2(pos, 1, 0, 1.08) + add_h2(pos, 2, 0, 1.08)
    return to_yz(pos + hs)
C('allyl', 'open shell', 'allyl X2A2', IDL + ' (C-C 1.386, 124.6)', allyl(), C2V, 'cc-pVDZ', 'B', [((2,), 1)],
  [((4,), 1), ((2,), 1)], spin=2, sym=4, why='prototype pi radical (3,3)')
C('allyl_c1sa2', 'excited states', 'allyl two lowest doublets (C1)', IDL, allyl(), C1, 'cc-pVDZ', 'B', [((2,), 1)],
  [((4,), 1), ((2,), 1)], spin=2, roots=2, sel=C2V, why='SA-2 doublets A2/B1 without symmetry')

def benzyl():
    a = hexagon_yz(['C'] * 6, 1.40, [None] + [('H', 1.08)] * 5)
    # vertex 0 is on +z at z = 1.40: add CH2 above it
    out = list(a) + [('C', 0.0, 0.0, 1.40 + 1.38)]
    for s in (1, -1):
        out.append(('H', 0.0, s * 1.08 * math.sin(math.radians(60)), 1.40 + 1.38 + 1.08 * math.cos(math.radians(60))))
    return out
C('benzyl', 'open shell', 'benzyl X2B1', IDL, benzyl(), C2V, 'cc-pVDZ', 'B', [(PI_C2V, 3)], [(PI_C2V, 4)], spin=2,
  sym=2, why='delocalized pi radical (7,7)')

def tmm():
    out = [('C', 0.0, 0.0, 0.0)]
    for k in range(3):
        a = math.radians(120 * k)
        y, z = 1.41 * math.sin(a), 1.41 * math.cos(a)
        out.append(('C', 0.0, y, z))
    pos = [(e, y, z) for e, _, y, z in out]
    hs = []
    for k in (1, 2, 3):
        hs += add_h2(pos, k, 0, 1.08)
    return out + to_yz(hs)
C('tmm_trip', 'open shell', 'trimethylenemethane 3A2\' (3B2 in C2v)', IDL + ' (D3h, C-C 1.41)', tmm(), C2V, 'cc-pVDZ',
  'B', [(PI_C2V, 2)], [(PI_C2V, 2)], spin=3, sym=3, why='non-Kekule triplet biradical (4,4)')
C('tmm_c1sa2', 'excited states', 'trimethylenemethane two lowest singlets (C1)', IDL + ' (D3h)', tmm(), C1, '6-31G*',
  'B', [(PI_C2V, 2)], [(PI_C2V, 2)], roots=2, sel=C2V, why='degenerate singlet biradical pair, SA-2')

def cbd(a, b):
    pos = [('C', a / 2, b / 2), ('C', -a / 2, b / 2), ('C', -a / 2, -b / 2), ('C', a / 2, -b / 2)]
    hs = [add_h(pos, i, [(i - 1) % 4, (i + 1) % 4], 1.08) for i in range(4)]
    return to_yz(pos + hs)
C('cbd_rect', 'open shell', 'cyclobutadiene rectangular X1Ag', IDL + ' (1.35/1.57)', cbd(1.35, 1.57), D2H, 'ANO-S-VDZP',
  'B', [(PI_D2H, 2)], [(PI_D2H, 2)], why='antiaromatic pi (4,4)')
C('cbd_sq_c1sa2', 'excited states', 'cyclobutadiene square, two lowest singlets (C1)', IDL + ' (1.44)', cbd(1.44, 1.44),
  C1, '6-31G*', 'B', [(PI_D2H, 2)], [(PI_D2H, 2)], roots=2, sel=D2H, why='square transition structure, SA-2')
C('pbenzyne', 'open shell', 'p-benzyne X1Ag', IDL + ' (ring 1.40)', benzene(1.40, 1.08, drop=(0, 3)), D2H,
  'ANO-RCC-VDZP', 'A', [(PI_D2H, 3), ((1, 5), 1)], [(PI_D2H, 3), ((1, 5), 1)], why='sigma biradical + pi (8,8)')
C('mbenzyne', 'open shell', 'm-benzyne X1A1', IDL + ' (ring 1.40)', benzene(1.40, 1.08, drop=(1, 5)), C2V, 'cc-pVDZ',
  'B', [((1, 3), 1)], [((1, 3), 1)], why='sigma biradical (2,2)')
C('no2_rad', 'open shell', 'NO2 X2A1', EXP + ' 1.194/134.1', tri_yz('N', 'O', 1.194, 134.1), C2V, 'ANO-RCC-VDZP', 'A',
  [(None, 4)], 'all', spin=2, why='bent triatomic radical (9,8)')
C('h2op', 'ion', 'H2O+ X2B1', EXP + ' 0.999/110.5', tri_yz('O', 'H', 0.999, 110.5), C2V, 'ANO-S-VDZP', 'A',
  {'core': {1: 1}}, H2O_V, charge=1, spin=2, sym=2, why='water cation (7,6)')
C('benzenep', 'ion', 'benzene+ 2B1g (D2h component)', EXP + ' neutral geometry', benzene(), D2H, 'cc-pVDZ', 'B',
  [(PI_D2H, 3)], [(PI_D2H, 3)], charge=1, spin=2, sym=4, why='Jahn-Teller cation, one component (5,6)')
C('c2h4p', 'ion', 'C2H4+ 2B3u', EXP + ' neutral geometry', ethylene_planar(), D2H, 'ANO-S-VDZP', 'A',
  [((1,), 1), ((2,), 1)], [((6,), 1), ((5,), 1)], charge=1, spin=2, sym=2, why='pi-ionized ethylene (3,4)')

# ------------------------------------------------------------------ transition metal complexes
def hexaaqua(rmo, roh=0.97, hoh=104.5):
    t = math.radians(hoh / 2)
    out = [(None, 0, 0, 0)]
    # axis, plane-partner axis for the H atoms
    for ax, pl in ((0, 1), (1, 2), (2, 0)):
        for s in (1, -1):
            o = [0.0, 0.0, 0.0]; o[ax] = s * rmo
            out.append(('O', *o))
            for hs in (1, -1):
                h = list(o)
                h[ax] += s * roh * math.cos(t)
                h[pl] += hs * roh * math.sin(t)
                out.append(('H', *h))
    return out
def aqua(m, r):
    a = hexaaqua(r)
    return [(m, 0.0, 0.0, 0.0)] + a[1:]
C('ti_aq', 'transition metal', '[Ti(H2O)6]3+ three lowest doublets (t2g^1, C1)', IDL + ' (Ti-O 2.03, Th water orientation)',
  aqua('Ti', 2.03), C1, 'ANO-RCC-VDZP', 'A', [], [((4, 6, 7), 3)], charge=3, spin=2, roots=3, sel=D2H, scfq=4,
  why='3d1 hexaaqua ion, SA-3 over the t2g components (1,3), C1, 178 basis functions')
C('v_aq', 'transition metal', '[V(H2O)6]3+ three lowest triplets (t2g^2, C1)', IDL + ' (V-O 1.99)', aqua('V', 1.99), C1,
  'ANO-RCC-VDZP', 'A', [], [((4, 6, 7), 3)], charge=3, spin=3, roots=3, sel=D2H, scfq=5,
  why='3d2 hexaaqua ion, SA-3 triplets (2,3), C1')
C('cr_aq', 'transition metal', '[Cr(H2O)6]3+ 4A2g', IDL + ' (Cr-O 1.96)', aqua('Cr', 1.96), D2H, 'ANO-RCC-VDZP', 'A',
  [], [((4, 6, 7), 3)], charge=3, spin=4, sym=1, scfq=6, why='3d3 hexaaqua ion, t2g^3 high spin (3,3)')
