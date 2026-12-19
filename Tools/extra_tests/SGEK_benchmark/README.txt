S-GEK benchmark: the 322 RASSCF tests of test/standard and test/additional
(state of branch rasscf_sgek, December 2026), for true timings of the
RASSCF orbital step SXSOlver = SX (super-CI) against SXSOlver = SGEK.

  RI/            386 inputs: 286 <test>.RI.input from the test suite and
                 100 ext001-ext100.RI.input external cases (see below);
                 RI integrals (RICD in every &GATEWAY, or in &SEWARD where
                 there is no &GATEWAY)
  Conventional/  385 inputs: 285 <test>.Conv.input + 100 ext*.Conv.input;
                 conventional integrals (NoCD)
  problematic/    28 inputs <test>.RI.input:   tests where SX and SGEK end at
                 different energies, or with other differences (see below),
                 RI only; to be looked at separately

Every input starts with a header line naming its variant and its source test.
The checkfile block is removed. In &GATEWAY/&SEWARD the integral keywords are
removed (NoCD, RICD, RIJ, RIJK, RIC, the Cholesky family, CDThreshold,
ThrCholesky, Span, aCD/acCD basis, CHOInput blocks) and replaced by RICD or
NoCD. In the other modules the CHOInput blocks and LocK/NoLK are kept for RI
and removed for conventional integrals. removed_keywords.txt lists every line
taken out, per variant, test and module.

The inputs carry no SXSOlver keyword (the default is SX). add_sxsolver.sh
writes copies with 'SXSOlver = SX' or 'SXSOlver = SGEK' after every &RASSCF:
  ./add_sxsolver.sh SGEK RI /tmp/RI_SGEK

problematic/ (energies or results differ between SX and SGEK in the scoring
runs of the S-GEK design note, sections 80, 83 and 86): different converged
energies, flat state-averaged directions, saddle points, geometry
optimisations or dynamics that take a different path, a downstream RASSI
abort (341), no convergence with either solver (484), and a test that is
not deterministic on master (360). The list was measured with each test's
own integral type; a test outside it may still differ with the other type.

Failing inputs (smoke run with the default SX, serial gfortran, December
2026): 54 test-derived inputs stopped with an error, nearly all in modules
after RASSCF (MCLR, CASPT2, MC-PDFT, ALASKA, QMSTAT, RASSI, ...) that do not
accept the other integral type or the changed input. Rule: cut where a
safe cut exists, remove the rest. cut_failing.py applied it; cut_list.txt
has the outcome per input:
  CUT     40 inputs end just before the failing module (header line says so);
          the >>FILE blocks after the cut point are kept; at least one
          RASSCF runs before the cut; all 40 then ran with rc = 0.
  REMOVED 14 inputs where no safe cut exists: the failing module sits in or
          after a >>DO/DoWhile/IF block that contains modules (172 188 248
          364 432 437 442 447 925), no RASSCF runs before the failure (932,
          989), or the error is not a module error (838: rc 1 after the last
          module; standard 012, 034: need the conventional OrdInt file).
  python3 cut_failing.py <make_benchmark.py output> <this folder> <smoke logs> [--apply]
tests.txt and problematic.txt list the inputs before this step: problematic.txt
names 31 tests, of which 3 were removed here (additional_188, additional_364,
standard_034), so problematic/ holds 28.

The inputs are copies made once from the tests (December 2026); they are not
kept in step with later changes of the tests. make_benchmark.py, tests.txt
and problematic.txt can regenerate the set from a test tree:
  python3 make_benchmark.py <OpenMolcas>/test tests.txt <out dir> problematic.txt

External cases (ext001-ext100)
------------------------------
100 CASSCF inputs designed from well-known literature benchmark systems, NOT
taken from test/standard or test/additional, to check that the suite above
does not bias the comparison (December 2026). Each case exists twice,
RI/extNNN.RI.input and Conventional/extNNN.Conv.input, identical except for
the header line and RICD/NoCD in every &GATEWAY. Each input starts with
comment lines: variant, system, basis, CAS(n,m), number of averaged states,
point group; charge, spin, state symmetry and geometry source; why the case
is included; how the start orbitals are made. Only &GATEWAY, &SEWARD, &SCF,
&RASSCF (and &EXPBAS) are used; no SXSOlver keyword (see add_sxsolver.sh).

  external.txt        one line per case: category, system, basis, group,
                      CAS(n,m), states, spin, start type, number of flagged
                      active occupations, design id
  external_smoke.txt  smoke run (serial gfortran, 1 thread), both variants:
                      nBas, CSFs, RASSCF iterations, final energies of all
                      roots, |E_RI - E_Conv|, active occupations, flagged
                      occupations, active-space deficit start -> final

Categories: 10 diatomics at equilibrium, 15 bond-breaking geometries,
9 polyatomic ground states (full valence, pi spaces), 11 organic
chromophores, 21 radicals/open shells/biradicals, 22 excited-state cases
(SA-2..SA-4, single excited states alone in their irrep, and C1 copies that
average states of different irreps), 7 ions (cations, one anion), 5
transition-metal cases (Cr2, VO, [Ti/V/Cr(H2O)6]3+). Groups: C2v 42,
D2h 27, C1 14, C2h 8, Cs 6, D2 3. Basis sets: cc-pVDZ 34, ANO-RCC-VDZP 28,
ANO-S-VDZP 21, 6-31G* 8, ANO-RCC-VTZP 3, cc-pVTZ 3, ANO-L-VTZP 2, STO-3G 1;
nBas 10-178 (median 47). Active spaces CAS(2,2)-CAS(12,12), up to 29248
CSFs; 21 state-averaged; spin multiplicities 1-4.

Geometries: approximate experimental r_e / microwave structures (literature
values quoted from memory, not refitted), otherwise idealized standard bond
lengths and angles (stated in each header); stretched and twisted points are
set by hand. Molecules are oriented so that the point group given by
explicit generators holds (linear along z, planar C2v/D2h in the yz plane,
planar C2h/Cs in the xy plane).

Starting orbitals and active spaces (column 'start' of external.txt):
  MB+EXPBAS  (ANO targets, 49 cases) closed-shell SCF and CASSCF in the
             minimal contraction of the same ANO family (ANO-RCC-MB,
             ANO-S-MB, ANO-L 2s1p/1s), where the virtuals are the
             antibonding valence orbitals and the active space is chosen;
             EXPBAS expands the orbitals to the target basis; then the
             CASSCF that is benchmarked. Both RASSCF runs count.
  SCF        (51 cases: cc-pVxZ, 6-31G*, STO-3G and four ANO-S-VDZP cases)
             closed-shell SCF in the target basis (charge chosen so that it
             is closed shell, occupations pinned with Occupied); active
             orbitals picked per irrep by chemistry (highest occupied; lowest
             virtuals, or most valence-like ones for cc-pVxZ/ANO); C1 copies
             take the choice of the symmetric case, mapped by orbital
             energy, with Alter.
MORT (projection between unrelated bases, the usual way to bring an MB
active space to cc-pVDZ) is not used: it needs C1 and the Tools/mort script,
which a build does not install; so the cc-pVxZ/Pople cases start from
canonical SCF orbitals, a deviation from the recommended workflow. Active-
space deficit start -> converged (external_smoke.txt) is below 1 in 98
cases; above 1 only for CH2 (ext053, ext054, cc-pVTZ). RI and conventional
runs end at the same state in all 100 cases (|dE| <= 1.9e-3, same root gaps
within 2e-3, same active occupations within 0.02).
25 cases have active natural occupations above 1.995 or below 0.005 (mostly
lone pairs in full-valence spaces; RASSCF prints a warning); they are kept
but marked (nflag) in external.txt and external_smoke.txt, since such
near-redundant rotations can dominate solver differences.

Keyword pins: every &RASSCF has Spin, Symmetry, nActEl, Inactive, Ras2 and
CIRoot (and Alter where needed); the charge follows from Inactive and nActEl
(stated in the header); &SCF has Occupied.

add_sxsolver.sh works on the whole folder; for the external cases only:
  ./add_sxsolver.sh SGEK RI <out dir>; keep <out dir>/ext*.SGEK.input
(MB+EXPBAS inputs get the keyword after both &RASSCF lines).
make_benchmark.py regenerates only the test-derived inputs (tests.txt); it
neither touches nor recreates the ext* files. These are regenerated with
  MOLCAS=<build with HDF5> python3 make_external.py <probe dir> <out dir>
from the case definitions in external_generator/ (needs numpy, h5py). It runs
closed-shell SCF probes that decide the orbital choice, so another build or
compiler may give different Alter/orbital choices.
