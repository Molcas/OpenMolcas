# Explicitly correlated (F12) corrections in OpenMolcas (development branch)

Perturbative F12 corrections with a Slater-type geminal
f12 = -(1/gamma) exp(-gamma r12) (fitted by 10 Gaussians, STG-10G),
fixed SP amplitudes (Ten-no) and the CABS approach (Valeev).

## Input

### GATEWAY
| keyword | meaning |
|---|---|
| `F12` | switch on F12 corrections for all subsequent correlated modules (MBPT2, CASPT2). Attaches the F12 auxiliary basis (ABS) to every atom; default `<valence basis>-OptRI` (e.g. cc-pVDZ-F12 -> cc-pVDZ-F12-OptRI). |
| `ABSB` / next line `<name>` | ABS name (overrides the default; also switches F12 on). |
| `ABSCholesky` | with `RICD`: generate the aCD RI basis from the products of OBS+ABS ("union" set). Default RI stays acCD (sufficient for relative energies; absolute DF error of E(F12) ~1e-5 Eh with acCD, ~1e-8 with the union set). |
| `F12Gamma` / `<g>` | geminal exponent for all F12 modules (default 1.0; cc-pVDZ-F12: 0.9, TZ: 1.0, QZ: 1.1 recommended); a module `F12Gamma` overrides it |
| `F12NGauss` / `<n>` | Gaussians in the geminal fit: 6, 8, 10 (default), for all modules |
| `F12Exact` | F12 integrals without density fitting even if an RI basis is defined (all modules) |

General options are GATEWAY keywords (passed on the RunFile: 'F12 Gamma',
'F12 NGauss', 'F12 Exact'); method options stay in the modules. The user
manual (gateway.rst, mbpt2.rst, caspt2.rst) documents all keywords.

Basis sets not in the Molcas library (cc-pVXZ-F12, OptRI) can be given
with `BASDIR` (files generated from the Basis Set Exchange).

### MBPT2 (closed-shell RHF reference)
MP2-F12 is computed automatically when F12 is on.
| keyword | meaning |
|---|---|
| `F12Gamma` / `<g>` | geminal exponent; overrides GATEWAY `F12Gamma` |
| `F12NGauss` / `<n>` | Gaussians in the geminal fit; overrides GATEWAY `F12NGauss` |
| `F12Exact` | exact four-center F12 integrals even if an RI basis is defined (as GATEWAY `F12Exact`) |
| `F12A`, `F12P` | diagnostic approximations (A; PySCF-type B), not for production |

Output: MP2-F12 correction E(F12) = closed-shell SF-[2]_R12 (geminal
part, full projector) + coupling with the conventional doubles (MP2 with
dressed integrals), and the CABS singles, all added to the MBPT2
correlation energy (coupled MP2-F12/3C(FIX)-type). The geminal-geminal
term is the exact Hylleraas term <psi1|F-E0|psi1> with Q12 = (1-o1)(1-o2)
- v1 v2 and the full Fock matrix (no GBC/EBC; see the exact B below); the
published closed-shell B0+X+Delta (exact only with GBC, H2O cc-pVDZ-F12:
3.0e-6 Eh higher) is printed and used with MOLCAS_F12_PUBLISHED=1.

### CASPT2 (CASPT2-F12)
With F12 on, for every state: CASPT2-F12 in the sense of Shiozaki and
Werner with fixed SP geminal amplitudes. The CASPT2 right-hand sides get
the geminal coupling <V|F Omega|0>, i.e. the effective operator
  1/2 sum W(r i|x j) E^{rx}_{ij} - sum s_ri E_ri,
  W(r i|x j) = sum_A [f_rA Fg^{ij}_{Ax} + Fg^{ij}_{rA} f_xA],
  s_ri = sum_A f_rA c_Ai (singles projector part of Omega),
with r, x any OBS orbital and i, j internal. It is built by the standard
MKRHSA-H (COUL/EXCH replaced by W through hooks, FIMO by the one-body part
of the operator): doubly external (cases F, G, H) and semi-internal
couplings (cases A-E, eq. 71 of Mol. Phys. 111, 607 (2013): f_xk terms and
the singles projector), so the CASPT2 amplitudes are coupled to the
geminals; then the geminal-only functional
(SF-[2]_R12, Kong-Valeev 2011, exact CASSCF RDMs) and [2]_S (Kong-Valeev
2010, H_D) are added to the energy of the state (and to the diagonal of
the MS effective Hamiltonian). The IPEA shift of the CASPT2 H0 acts only on the conventional amplitudes
(the geminal functions lie outside the internally contracted space where
the shift is defined; SF-[2]_R12 and [2]_S use the plain Fock operator).
The F12 recovery of the basis-set limit is essentially the same at IPEA 0
and 0.25 (supplement f12int/tests/benchmark_rel/RESULTS.md, "IPEA shift
dependence"). The F12 Fock operator f = h + J[D] - 1/2 K[D]
uses the same density as the CASPT2 H0 Fock operator (state-averaged for
XMS, state-specific for SS/MS/RMS; checked against EPSI/EPSA/EPSE and
against all OBS blocks of FIFA).

FOCKtype G1/G2/G3 (Andersson 1995) apply the same exchange-type correction
to the F12 Fock operator: A = 1/2 K[D(2-D)] (active density), G1 changes the
inactive-active, external-inactive, active-active and external-active
blocks, G2/G3 only the active-active block. "External" means the OBS
virtuals plus the CABS (projector 1 - P_occ in the union space), so that
the zeroth-order operator does not depend on the OBS/CABS partitioning.
The correction is non-local and enters like the exchange (F' = F + dF,
K' = K - 2 dF in the complete-basis B0 term).

The V term of SF-[2]_R12 is evaluated exactly, V = 2 <J|H Omega_J|J>
with the true 3-RDM (MKTG3 + core by Wick's theorem, the MS coupling
code). The published V uses the cumulant-approximated 3-RDM, which is
exact only for closed-shell determinants; its error is 4-6% of the F12
correction for open shells (brute force, `supplement f12int/tests/sf2r12_openshell_bf.py`)
and 2e-5..2e-4 Eh for H2O CAS(4,4) singlets. Both values are printed.

The geminal-geminal terms are evaluated exactly as well: B = <psi1|F-E0|psi1>
(psi1 = Omega_J|J>), the Hylleraas functional of the paper (eq. 7) instead
of B0+X+Delta (eqs. 8-14: cumulant 3-RDM, screening, and the neglect of
<psi1|Omega F_N|0>, which needs the Fock-contracted 4-RDM). As in
Shiozaki-Werner CASPT2-F12, only the RI approximations remain.
psi1 = psi_D + psi_S (doubly external pairs; CABS-internal pairs and singles,
sum_A E_Ap chi^A_p|0> with internal operators chi); external contractions
reduce everything to products of at most three E's with or without
F' = F-E0 at the right end; <X F'> = <0|X|0'> with |0'> = (F_act + c)|0>
(a CI vector, GETSGM2; MKTG3 transition RDMs) plus the core-to-active Fock
part by Wick's theorem. The complete-basis terms (B0 commutator term and
f12^2) are those of the published formula, the rest is over OBS+CABS.
Effect: closed shells 1e-7..3e-6 Eh (non-GBC), CAS/open shells
1e-6..1e-4 Eh, dominated by <psi1|Omega F_N|0> with the complete f12^2.
Exact B is invariant to the rotation of an empty active orbital (the
published B0+X+Delta is not). Cost O(nI^6 nCABS), memory 3 nI^6 (RDM
tables over all internal orbitals, core included).
| keyword | meaning |
|---|---|
| `F12Gamma` / `<g>` | geminal exponent (default 1.0) |
| `F12Cumulant` | SF-[2]_R12 as published: V with the cumulant 3-RDM and B0+X+Delta (default: exact V and B) |
| `F12NOThreshold` / `<thr>` | geminals only from the correlated natural orbitals with occupation > thr (default 0: all orbitals) |

`F12NOThreshold` (Kong, Valeev, JCP 135, 214105, sec. II.C): the correlated
internal orbitals are rotated to the natural orbitals of the state's D1 and
the weakly occupied ones are removed from the geminal (generating) space.
Unlike the literal suggestion of the paper the 1- and 2-RDMs are not
truncated: all contractions stay exact, only Omega is restricted (SP
amplitudes 3/8 P P + 1/8 P P with P the projector onto the kept NOs). The
geminal blocks of a single state are formed directly in its NOs, over the
kept NOs only (see "Generator-restricted blocks" below). With several
states (MS/XMS/RMS) the blocks are formed once for all correlated orbitals
and cached; each state rotates a copy to its NOs and zeroes the dropped
generators (a block is linear in its generator orbital, so this equals the
direct truncated pass; checked to 1e-12; XMS reuses the blocks, MS with
state-specific orbitals recomputes them, as without a threshold). The
coupling dressing is rotated back, the exact V and the MS couplings use
the NOs of state J (transition RDMs rotated). Any thr > 0 rotates; with
nothing dropped all results equal thr = 0 (regression with thr = 1e-14:
1e-9). Effect (thr 0.05, H2O CAS(4,4) cc-pVDZ-F12, two NOs at 0.0217 and
0.0213 dropped): SF-[2]_R12 +0.89 mEh (of -50.9 mEh), coupled E2 +0.03 mEh.

MS/XMS/RMS-CASPT2-F12: the F12 couplings between the states are added to
the effective Hamiltonian, HEFF(I,J) += <I|H Omega_J|J> (I /= J), with
Omega_J the geminal operator of state J (SP amplitudes, singles projector
with the RDMs of J). They are evaluated from the transition 1-, 2- and
3-RDMs <I|...|J> (MKTG3, as in HEFVAL; the closed core is added by Wick's
theorem) over the internal orbitals of state J:
  1/2 t G2 [Y - (OBS,OBS) g r] + T_Ax [h_yA G2 + (yA|zw) G3]
  - T_Ak (D_J^-1 G2_J) [h_yA G1 + (yA|zw) G2].
The output lists every coupling and, for I = J, <J|H Omega_J|J> next to
the cumulant V/2 of SF-[2]_R12 (they differ by the cumulant approximation
of the 3-RDM, ~1e-5..1e-4 Eh; the exact diagonal is used as V).
The geminal-geminal coupling B(I,J) = <psi1_I|F_J - E0_J|psi1_J> (bra
psi1_I with the singles projector of I) is evaluated exactly like the
diagonal exact B (CASPT2_F12_ExactB(I,J)): transition tables <I|..|J>,
<I|..|J'> (|J'> = (F_J - E0_J)|J>), the second half of DS from <J|..|I>
with s_I, the complete-basis B0 tensor contracted with Gamma^{IJ}. By
default the off-diagonal elements have the Hylleraas form of the diagonal
(2V + B): HEFF(I,J) += 2 <I|H Omega_J|J> + B(I,J), which the symmetrization
in MLTCTL turns into <I|H Omega_J|J> + <J|H Omega_I|I> + (B(I,J)+B(J,I))/2.
The projective form HEFF(I,J) += <I|H Omega_J|J> remains with F12Cumulant,
with F12NOThreshold (state-specific generators) and with
MOLCAS_F12_MSPROJ=1. Validation: `supplement f12int/tests/ms_exactb_bf.py` (H4, two
roots, state-specific Fock, as ms_ic_h4.input): the transition-table
formulas reproduce the brute-force <psi1_I|F_J-E0_J|psi1_J> to 1e-17, and
all RI-space terms (DD_ext corr, DD_int with the true f12^2, DS, SS) agree
with Molcas at the level of the diagonal (STG-14G: ~2e-8 Eh); the
complete-basis DD_ext(T1) differs from the RI model on and off the
diagonal (model). Effect: H4 MS energies 1e-6 Eh, H2O CAS(4,4) MS 2.7e-5 Eh.
The conventional couplings <I|H|T_J> (HEFVAL) use the coupled amplitudes
T_J, so all geminal couplings of the first-order space (doubly external and
semi-internal) enter the off-diagonal elements; HEFVAL needs the undressed
RHS (H only) on IVECW, which is saved before the dressing and restored
after the CASPT2 equations (RHS vector 7).

### Gradients
F12 energies have no analytic gradients: ALASKA automatically computes
numerical gradients of the F12-corrected energy (geometry optimizations
work without further input).

## Implementation notes
- Integrals: Gaussian-geminal kernels in the Rys machinery (`Rys_Hook`),
  union OBS+ABS indexing (`F12_Union`), CABS by SVD (`F12_CABS`).
- Integrals over MOs: exact in-core transformation (`F12_Transform`) or
  robust density fitting with the RI basis (`F12_DF`, default with RI):
  batched three-center integrals, metric V^-1/2 with relative cutoff
  1e-10, OBS-only passes for (ij|K|kl) kernels, ABS-ABS pairs only for J.
- Product kernels: f12^2 and |grad f12|^2 are the squares of the fitted
  f12 (55 Gaussians for 10G, consistent with f12; a direct fit of
  exp(-2 gamma r) is not: 7e-4 Eh). For the built-in 10G fit |grad f12|^2
  is re-expanded in 28 Gaussians (the 10 most diffuse products exactly,
  the rest fitted; kernel error 5e-9 volume-integrated,
  `supplement f12int/tests/stg_compress.py`): that pass is about 2x cheaper, E(F12)
  changes 1e-10 (H2O) to 5e-10 Eh (benzene). f12^2 stays exact: B is far
  more sensitive to it (fits of the same quality: 1e-9 to 5e-9 Eh).
  `MOLCAS_F12_NOCOMPRESS=1`: exact products. 6G/8G and MOLCAS_F12_FIT
  fits always use the exact products.
- SF-[2]_R12 energy (`F12_SF2R12`), with eq. 13 of the paper corrected
  (both internal-CABS pair orders); validated by a two-electron brute
  force (`supplement f12int/tests/sf2r12_bruteforce.py`).
- [2]_S: Sylvester form of eq. 15 with eq. 26 (Dyall-type H_D),
  spin-adapted (spin-free excitations E_ay|0>, spin-averaged Fock, as the
  CABS singles of Molpro CASPT2-F12/MRCI-F12), valid for any multiplicity.
  The per-virtual systems are solved in the natural orbitals of D with
  occupation > 1e-10 (an empty active natural orbital gave a singular
  system). Validated for doublets and triplets (with and without core) by
  a many-electron brute force (`supplement f12int/tests/s2_openshell_bf.py`, exact
  to <=6e-10), Molcas = PySCF formula (H3 doublet 4e-10, H4 triplet 6e-9,
  orbital convergence). The spin-orbital variant of the paper (per-spin
  excitations, spin-dependent Fock) is not spin-adapted and differs for
  open shells (H4 triplet: +3e-4 Eh) and depends on M_S (spin-free
  M_S = 1 vs M_S = 0 of the same triplet: equal to 5e-10); not implemented.
- Generator-restricted blocks (F12_GemBlocks, MBPT2 and CASPT2): the four
  geminal passes (f12, f12/r12, f12^2, |grad f12|^2) half-transform only
  the geminal-generating orbitals (no frozen core, no truncated NOs); the
  blocks keep the full internal dimension with zero rows elsewhere (formed
  in the leading part of the arrays and expanded in place), Y(x,r,y,s)
  from the transposed block (r x|y s). All consumers (SF-[2]_R12, exact
  B, couplings, MS couplings, CASPT2 exact B) use only generator values in
  these index positions (masked by lCorr). The DF Coulomb part of the
  robust fit is mapped (AHg W, F12_DF_Restrict), no extra pass. The
  Coulomb pass (g blocks, Fock, [2]_S) keeps all internal orbitals. The
  DF three-center integrals themselves do not depend on the orbitals;
  half-transformation and blocks scale with nGen (nGen^2). The diagnostic
  MBPT2 approximations A/P and MOLCAS_F12_DUMP use the full passes.
- MPI (OpenMolcas built with MPI and GA): the integral passes are
  distributed round robin over the processes, the three-center quartets
  (aux shell, shell pair) and two-center quartets of F12_DF and the
  canonical shell quartets of the exact path (F12_Eval_All); the linear
  results (half-transformed H, metric, Coulomb vector, I1) are summed
  (F12_GSum = GADGOP). The kept Coulomb three-center integrals are not used
  in parallel runs (J by a second distributed pass). The SF-[2]_R12
  contractions (Gen: share of the contracted index; Delta: share of y),
  the exact B (share of the second RI index, memory divided too) and the
  DF blocks (share of the auxiliary index) are split with sums of small
  results (B of the DF blocks: full block); CABS, Coulomb/Fock, [2]_S and
  the RDM tables of the CASPT2 exact B are replicated. Serial builds:
  unchanged code path (no-op sums). The eigen- and singular-vector
  decompositions of the replicated parts (CABS, metric, virtual and natural
  orbitals: F12_Syev, SVD_Left) take rank 0's result (Rank0_Sync): in a
  degenerate subspace the processes may otherwise get differently rotated
  vectors, and the distributed sums mix them (LiH, 2 processes: E(F12)
  off by 2e-4 Eh). The F12 part does not rely on MKL_CBWR; the
  parallel SCF/RASSCF before it may (see parainst.rst).
  The distributed passes use the orbitals (and the fitted Coulomb density)
  of the master process (F12_Bcast): the processes may hold different
  rotations of degenerate orbitals (each canonicalizes with its own
  rounding), and partial results with different orbitals do not add up
  (benzene: 1e-5 errors in the half-transformed integrals, Fock check
  off by 0.27 Eh, while single-process runs were correct). Any further
  distributed step must take its orbital-dependent input from the master.

## Limitations
- [2]_S with an empty (or nearly empty) active orbital is ill-defined:
  rotating it with the virtuals leaves E(CASSCF) unchanged but changes
  [2]_S (H3 1 core + CAS(1,2): 3e-7 Eh for 0.3 rad). So are conventional
  CASPT2 and B0/X; V (exact and cumulant) is invariant. The singles
  projector Q_S uses the NO pseudo-inverse of D1 (occ > 1e-10) in the
  exact V, the MS couplings and the coupling dressing (before 7da5a09c0 /
  204f8f4a2 a plain inverse amplified rounding noise: 1e-4 Eh in V).
- MS F12 couplings: no [2]_S-type state couplings; cost of <I|H Omega_J|J>
  O(nI^3 (nAct+3)^3 nCABS) per state pair.
- CASPT2-F12: the semi-internal couplings are not small in general (H4
  CAS(2,2): 14% of the doubly external coupling; H2O CAS(4,4) -0.31 mEh,
  13%); environment variable MOLCAS_F12_NOSEMI=1 restricts the coupling to
  cases F, G, H (development aid).
- Exact B: the three-E (3-RDM level) tables are sparse lists over the
  core-balanced index patterns (core orbitals doubly occupied), so memory
  and table time grow mildly with the inactive space (no nI^6 arrays; the
  six-index amplitude contractions are evaluated at the non-zero entries).
  The active part is dense: nAct^6 entries. The F12-F12 couplings between
  states B(I,J) use the same tables (transition RDMs), not with NO truncation.
- Memory: the f12 block R(i,P,j,Q) is stored pair-symmetric packed
  (nI^2 nP (nP+1)/2, F12_RPack); decapentaene CAS(10,10) DZ-F12 needs ~29 GB.

## Validation (selection)
- MO integrals vs PySCF to 1e-12; MP2-F12 vs PySCF with exact STG
  integrals (fit error 6e-8 Eh); SF-[2]_R12 Fortran vs numpy 1e-12;
  RHF limit of CASPT2 + F12 = MBPT2 exactly (C1, C2v, RI).
- MS couplings: exact vs brute force (ms_coupling_bf.py: H2, 2 electrons;
  ms4e_bf.py: H4, core + CAS(2,2), 3-RDM terms) to 1e-16 in the RI model;
  OpenMolcas vs the same formula with exact Yukawa Y: 1e-7 (STG fit);
  C1 = D2h for H2 (ms_coupling_h2_*.input).
- CASPT2-F12 coupling with the Molcas H0 (IPEA 0): brute force over the
  explicit internally contracted space (ic_coupling_bf.py, H4, 1 inactive
  + CAS(2,2) / CAS(2,1), RI model, exact STG) vs ic_coupling_h4*.input:
  conventional E2 5e-9; coupled E2 -5e-7 (STG-10G), +1e-7 (14G fit via
  MOLCAS_F12_FIT): the fit error; semi-internal part 2e-9 (14G), CAS(2,1)
  -1.070e-9 vs -1.073e-9. C1 = C2v (H2O CAS(4,4)) to 2e-9; RI path
  gives the same semi-internal shift.
- FOCKtype G1/G2/G3 (ic_coupling_h4_g1.input, ic_coupling_bf.py and
  sf2r12_openshell_bf.py with fock=G1|G2|G3, H4 1 inactive + CAS(2,2)):
  F12 Fock vs FIFA 1e-13 (all OBS blocks, SS/MS/XMS); coupling shift
  G - standard to 3e-9 (the CABS blocks of G1 alone shift it 2.9e-8);
  exact B change 1e-9 per term after the full true-f12^2 correction of
  DD_int (RI-model DD_int sees only 1/10 of the G effect). The
  conventional CASPT2-G1 E2 itself differs from P F P by 6.5e-8 Eh
  (G2/G3 exact; outside the F12 code).
- MS-CASPT2-F12 end to end (ms_ic_bf.py vs ms_ic_h4.input, H4, 2 roots,
  state-specific H0): F12 shifts of E2 for both states and of the
  couplings <I|H|T_J> agree to 0.01-0.04% (<= 2e-7 Eh) and ~1e-8 with a
  14G fit; the geminal couplings <I|H Omega_J|J> need the exact Yukawa Y
  (the RI-model values differ, see ms4e_bf.py).
- The conventional brute force exposed a bug in OpenMolcas CASPT2 itself:
  the VJTU-VJAI (A-E) H0 couplings (sgm.F90 and offdns.F90, KOD 4/5) were
  a factor sqrt(2) too large compared with P F P; fixed in dea7aadfc
  (ae_coupling_test.py, ae_coupling_h6.input: H4 and H6, both roots, exact
  to 4e-10 afterwards; MS couplings <I|H|T_J> to 1e-11). Only references
  with f_ai /= 0 change (SA/MS, CIONLY); test 074 updated (3e-7 Eh).
- NO truncation (F12NOThreshold), all with masked/projected SP amplitudes
  in the reference scripts (option `not`): H2O CAS(4,4) thr 0.05 vs
  sf2r12_pyscf.py (exact STG): truncation shifts of V, B0, X, Delta agree
  to 5e-9, 2.5e-8, 4e-10, 5e-10 Eh; H4 1 core + CAS(2,2) CASSCF thr 0.2
  vs sf2r12_openshell_bf.py (`cas=2,3` reaches the Molcas CASSCF): exact V
  - cumulant V to 2e-8 (14G); coupled E2 vs ic_coupling_bf.py: truncation
  shift 1.8e-8; MS (ms_ic_bf.py, which now also prints exact-Yukawa-Y
  values of <I|H Omega_J|J> and of the exact V): <2|H Omega_1|1> 2.131510e-4
  vs Molcas 2.131520e-4, exact V 1.2e-7 (14G).
- Exact B (<psi1|F-E0|psi1>): sf2r12_openshell_bf.py option exactb
  (vector evaluation, decomposition DD/DS/SS exact to 1e-17) / exactbr
  (RDM tables as in Fortran, plus the true-f12^2 correction that makes the
  RI-model value comparable): exact - published, Molcas vs brute force:
  H4 CASSCF(2,2) -8.32569e-5 / -8.32191e-5, H4 RHF 1.40713e-7 / 1.39248e-7,
  H3 doublet CAS(3,3) -9.13990e-5 / -9.14006e-5, H4 triplet -7.67862e-6 /
  -7.65457e-6, H4 truncated (thr 0.2) -7.27994e-5 / -7.28025e-5 (10G fit).
  RHF limit CASPT2 = MBPT2 (both exact) to 5e-11.
- CI verification: unit test `unit_tests/f12` (`ctest -R test_f12_gg`,
  the geminal kernels) and `test/additional/955`-`976`; run
  `pymolcas verify additional:955 ... additional:976` after F12 changes.

## Feature -> verification test

| Feature (keyword) | Tests |
|---|---|
| MP2-F12, exact integrals (MBPT2) | 959 (C1) |
| MP2-F12 with density fitting (RICD acCD) | 960 (C2v) |
| ABSCholesky (union OBS+ABS aCD RI basis), F12NGauss, F12Exact with RI | 974 |
| MP2-F12 diagnostic B approximations (F12A, F12P) | 974 |
| SS-CASPT2-F12: SF-[2]_R12 with exact V and B, [2]_S, coupled amplitudes incl. semi-internal classes | 955 (C2v), 957 (CAS(2,1)), 961 (C1, brute-force validated) |
| RHF limit (no active orbitals) = coupled MP2-F12 | 958 |
| MS-CASPT2-F12 inter-state couplings incl. B(I,J) | 956 (C2v, RICD), 962 (C1) |
| XMS-CASPT2-F12 (no inactive orbitals) | 968 |
| RMS-CASPT2-F12 | 975 |
| Open shells (doublet, triplet): exact V/B, spin-adapted [2]_S | 963, 964; MS doublets 965 |
| F12Cumulant (published cumulant V and B) | 973 |
| F12NOThreshold (natural-orbital truncation of the geminal generators) | 967 (SS), 966 (MS) |
| FOCKtype G1 / G2 / G3 with F12 (CABS extension) | 969 / 975 / 975 |
| CABS singles (MP2 singles, [2]_S) | every test |
| GATEWAY F12, ABSB, F12Gamma | 959-966, 968, 969 (ABSB), 959, 960 (F12Gamma); F12 in all |
| Symmetry vs C1 | C2v/D2h: 955-958, 960, 967, 974, 976; C1: 959, 961-966, 968, 969, 973, 975 |
| Numerical gradient (ALASKA with F12) | 976 |

- Brute-force validation scripts, the development regression runner
  (`run_f12_regression.py`, tighter tolerances than CI) and the benchmark
  generators are distributed separately (supplementary material of the
  CASPT2-F12 paper, `f12int/tests/`).
