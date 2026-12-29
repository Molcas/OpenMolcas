.. index::
   single: Program; RASSI
   single: RASSI

.. _UG\:sec\:rassi:

:program:`rassi`
================

.. only:: html

  .. contents::
     :local:
     :backlinks: none

.. xmldoc:: <MODULE NAME="RASSI">
            %%Description:
            <HELP>
            The RASSI program calculates overlaps, and matrix
            elements of one-electron operators, and of the electronic Hamiltonian,
            over a basis of RASSCF wave functions, which may each have its own
            independent set of orbitals. Energies and matrix elements are
            computed also for the non-interacting linear combinations of states,
            i.e., doing a limited CI using the RASSCF states as a non-orthogonal basis.
            RASSI is extensively used for computing dipole oscillator strengths.
            Finally, it can also compute e.g. spin-orbit interaction matrix elements,
            transition dipole moments, (bi-)natural orbitals and other quantities.
            </HELP>

The
:program:`RASSI` (RAS :index:`State Interaction`) program forms overlaps and
other :index:`matrix
elements <single: Matrix elements; RASSCF>` of the Hamiltonian and other operators
over a wave function basis, which consists of RASSCF wave functions,
each with an individual set of orbitals. It is extensively used
for computing dipole :index:`oscillator strengths <single: Oscillator strength>`, but any
one-electron operator, for which the :program:`Seward` has computed
integrals to the :file:`ORDINT` file, can be used, not just dipole
moment components.

Also, it solves the Schrödinger
equation projected on the space spanned by these wave functions,
i.e., it forms non-interacting linear combinations of the input
state functions, and computes matrix elements over the resulting
eigenbasis as well.

Finally, using these spin-free eigenstates as a basis, it can
compute spin--orbit interaction matrix elements, diagonalize
the resulting matrix, and compute various matrix elements over
the resulting set of spin--orbit eigenstates.

If only matrix
elements of some one-electron operator(s), such as the dipole
transition moments, are required, the calculation of Hamiltonian
matrix elements and the transformation to the eigenbasis of this
matrix can be skipped. However, if any states have the same symmetry
and different orbitals, it is desirable to use the transitions strengths
as computed between properly non-interacting and orthonormal states.
The reason is that the individually optimized RASSCF states are
interacting and non-orthogonal, and the main error in the computed
transition matrix elements is the difference in electronic dipole
moment times the overlap of any two states involved. For excited
states, the overlap is often in the order of 10%.

Please note: Due to the increasing number of calculations done with
a hundred input states, or more, there has been a demand to change
the output. Until |molcas| 6.2, the default assumption has been to print
all expectation values and matrix elements that can be computed from
the selection of one-electron integrals. From 6.4, this is requested by
keywords, see the keyword list below for :kword:`XVIN`, :kword:`XVES`, :kword:`XVSO`, :kword:`MEIN`,
:kword:`MEES`, and :kword:`MESO`.

Apart from computing oscillator strengths, overlaps and Hamiltonian
matrix elements can be used to compute :index:`electron transfer rates <single: Electron transfer rate>`, or
to form :index:`quasi-diabatic states <single: Quasi-diabatic states>` and reexpress matrix elements over a
basis of such states.

The CSF space of a RASSCF wave function is closed under deexcitation.
For any given pair of RASSCF wave functions, this is used in the
way described in reference :cite:`Malmqvist:86` to allow the pair of orbital
sets to be transformed to a biorthonormal pair, while simultaneously
transforming the CI expansion coefficients so that the wave functions
remain unchanged. The basic principles are the same as in the earlier
program :cite:`Malmqvist:89`, but is adapted to allow RASSCF as well as
CASSCF wave functions. It uses internally a Slater determinant
expansion. It can now use spin-dependent operators,
including the AMFI spin--orbit operator, and can compute matrix elements
over spin--orbit states, i.e. the eigenstates of the sum of the
spin-free hamiltonian and the spin--orbit operator.

One use of the RASSI eigenstates is to resolve ambiguities due
to the imperfect description of highly excited states.
Association between individually optimized states and the exact
electronic eigenstates is often not clear, when the calculation
involves several or many excited states. The reason is that the
different states each use a different set of orbitals. The State
Interaction calculation gives an unambiguous set of non-interacting and
orthonormal eigenstates to the projected Schrödinger equation, and
also the overlaps between the original RASSCF wave functions and the
eigenstates. The latter is a very efficient diagnostic, since it
describes the RASSCF states in terms of one single wave-function basis
set.

.. index::
   single: RASSCF; Multiple solutions

To make the last point clear, assume the following situation:
We have
performed three RASSCF calculations, one where we optimize for the
lowest state, one for the first excited state, and one for the 2nd
excited state in the same symmetry. The active orbitals are fairly
much mixed around, so a simple inspection of the CI coefficient is
insufficient for comparing the states. Assume that for each state, we
have calculated the three lowest CI roots. It can now happen, that the
2nd root of each calculation is a fair approximation to the exact 2nd
eigenstate, and the same with the 3rd, or possibly that the order gets
interchanged in one or two of the calculation. In that case, a RASSI
calculation with these 9 states will give three improved solutions
close to the original ones, and of course 6 more that are considered
to be the removed garbage. The overlaps will confirm that each of the
input states consists mainly of one particular out of the three lowest
eigenstates. This situation is the one we usually assume, if no
further information is available.

However, it happens that the active orbitals of the three calculations
do not span approximately the same space. The orbital optimization
procedure has made a qualitatively different selection of correlating
orbitals for the three different calculation. Then the :program:`RASSI`
calculation may well come out with 4 lowest roots that overlap
strongly with the original RASSCF states. This may change the
assignments and may also give valuable information about the
importance of some state. The natural orbitals of the eigenstates will
show that the active space used in the RASSCF was in some way
inappropriate.

Another bothersome situation is also solved by the RASSI method. The
analysis of the original states in terms of RASSI eigenstates may
reveal that the three optimized RASSCF states consists mainly of TWO
low RASSI eigenstates! This is because the RASSCF optimization
equations are non-linear and may sometimes offer spurious extra
solutions. Two of the calculations are in this case to be regarded
qualitatively, as two different (local) solutions that
approximate (imperfectly) the same excited state. Also in this case, the
natural orbitals will probably offer a clue to how to get rid of the
problem. Extra solutions rarely occur for low states in CASSCF
calculations, provided a generous active space can be afforded.
Problems occur when the active space is too small, and in
particular with general RASSCF calculations.

A further application is the preparation of a suitable orbital basis
for a subsequent CI calculation. Note that such an application also
allows the use of badly converged RASSCF wave functions, or of RASSCF
wave functions containing multiple minima solutions close to a common
exact eigenstate. In effect, the :program:`RASSI` program cleans up the situation
by removing the errors due to bad convergence (pushing the errors into
a garbage part of the spectrum). This requires that the set of input
states (9 in this example) provides flexibility enough to remove at
least a major part of the error. As one would expect, this is usually
true: The erratic non-convergent, or the too slowly convergent, error
mode is to a large extent spanned by the few lowest RASSCF wave
functions.

Finally, there are situations where there is no problem to obtain
adiabatic RASSCF solutions, but where it is still imperative to use
RASSI natural orbitals in a subsequent CI. Consider the case of
transition metal chemistry, where there is in general two or more
electronic states involved. These states are supposed to interact
strongly, at least within some range of interatomic distances. Here,
an MCSCF solution, such as RASSCF, will have at least two very
different solutions, one associated with each configuration of the
transition metal atom. Using one set of orbitals, one electronic state
has a reasonably described potential energy curve, while other states
get pushed far up in energy. Using another set of orbitals, another
state gets correctly described. In no calculation with a single
orbital set do we obtain the avoided crossings, where one switches
from one diabatic state to another. The only way to accomplish this is
via a RASSI calculation. In this case, it is probably necessary also to
shift the energies of the RASSCF states to ensure that the crossing
occur at the correct places. The shifts can be determined by
correcting the atomic spectrum in the separated-atoms limit.

Note, however, that most of the problems described above can be
solved by performing state-averaged RASSCF calculations.

.. In the latest version of |molcas|, derivatives of transition dipole moments
   have been added to RASSI :cite:`Bernhardsson:99b`. The derivatives are
   calculated as the matrix element of the product of the (CI/orbital)
   rotation operator and the dipole moment operator.

.. index::
   pair: Dependencies; RASSI

.. _UG\:sec\:rassi_dependencies:

Dependencies
------------

The :program:`RASSI` program needs one or more :file:`JOBIPH` files produced
by the :program:`RASSCF` program. Also, it needs a :file:`ONEINT` file from
:program:`SEWARD`, with overlap integrals and any one-electron
property integrals for the requested matrix elements. If Hamiltonian
matrix elements are used, also the :file:`ORDINT` file is needed.
GASSCF wave functions are not supported yet: :program:`RASSI` stops with an input error
if any of the wave functions is of GASSCF type.

.. For derivatives the :program:`RASSI` needs the :file:`MCKINT` file
   produced by :program:`MCKINLEY` and :program:`MCLR` containing
   the derivatives of the dipole operator and the orbital rotations and the
   state transfer operators.

   The existence of a file with the name :file:`MCKINT1` will automatically
   change :program:`RASSI` to from ordinary calculation of state interaction
   properties, to calculation of derivatives of state interaction properties,
   like transition dipole derivatives and non adiabatic coupling constants.

   It is important that if derivatives of state interaction properties should
   be calculated, the expansion center for that property must be (0,0,0).
   For derivatives of transition dipole moments, the following keyword has to be
   added to the :program:`SEWARD` input. ::

     Center= 1; 1 0.0 0.0 0.0

.. index::
   pair: Files; RASSI

.. _UG\:sec\:rassi_files:

Files
-----

Input files
...........

.. class:: filelist

:file:`ORDINT*`
  Ordered two-electron integral file produced by the :program:`SEWARD`
  program. In reality, this is up to 10 files in a multi-file system,
  named ORDINT, ORDINT1,...,ORDINT9. This is necessary on some platforms
  in order to store large amounts of data.

:file:`ONEINT`
  The one-electron integral file from :program:`SEWARD`

:file:`JOBnnn`
  A number of :file:`JOBIPH` files from different :program:`RASSCF` jobs.
  An older naming convention assumes file names :file:`JOB001`, :file:`JOB002`, etc. for these files.
  They are automatically linked to default files named :file:`$Project.JobIph`,
  :file:`$Project.JobIph01`, :file:`$Project.JobIph02`, etc. in directory :file:`$WorkDir`,
  unless they already exist as files or links before the program starts.
  You can set up such links yourself, or else you can specify file names
  to use by the keyword :kword:`IPHNames`.

:file:`JOBIPHnn`
  A number of :file:`JOBIPH` files from different :program:`RASSCF` jobs.
  The present naming convention assumes file names JOBIPH, JOBIPH01, etc. for
  such files, when created by subsequent :program:`RASSCF` runs, unless
  other names were specified by input.
  They are automatically linked to default files named :file:`$Project.JobIph`,
  :file:`$Project.JobIph01`, :file:`$Project.JobIph02`, etc. in directory :file:`$WorkDir`,
  unless they already exist as files or links before the program starts.
  You can set up such links yourself, or else you can specify file names
  to use by the keyword :kword:`IPHNames`.

:file:`AUXRFIL1`, :file:`AUXRFIL2`
  Copies of the runfiles of the first and second dimer calculation. Only needed for Frenkel exciton
  calculations, see :numref:`UG:sec:rassi_exciton`.

  .. :file:`MCKINTn`
       A number of :file:`MCKINT` files from different Single state calculations.
       The numbering of the MCKINTn files should be the same as the
       numbering of JOBnnn files, files with the same number should correspond to
       the same state.

Output files
............

.. class:: filelist

:file:`SIORBnn`
  A number of files containing natural orbitals, (numbered sequentially as
  :file:`SIORB01`, :file:`SIORB02`, etc.)

:file:`BIORBnnmm`
  A number of files containing binatural orbitals for the transition between
  states ``nn`` and ``mm``. Each such file contains pairs of orbitals, in the same format
  as the :math:`\alpha` and :math:`\beta` components of UHF orbitals. The file for transition
  to state ``nn``\ =2 from state ``mm``\ =1 will be named :file:`BIORB.2_1`.

:file:`TOFILE`
  This output is only created if :kword:`TOFIle` is given in the input.
  It will contain the transition density matrix computed by :program:`Rassi`.
  Currently, this file is only used as input to :program:`QmStat`.

:file:`EIGV`
  Like :file:`TOFILE` this file is only created if :kword:`TOFIle` is given
  in the input. It contains auxiliary information that is picked up
  by :program:`QmStat`.

:file:`NTORB` and :file:`MD_NTO`
  This output is only created if :kword:`NTOCalc` is given in the input. The files
  will contain natural transition orbitals in INPORB (:file:`NTORB`) and Molden (:file:`MD_NTO`) formats.

:file:`EXCMON1`, :file:`EXCMON2`
  Data of monomer A and B (orbitals, state energies, transition densities and Coulomb intermediates) for
  Frenkel exciton calculations. They are written if :kword:`MONA` or :kword:`MONB` is given in the input,
  and read when :kword:`EXCItonics` is given.

  .. :file:`UNSYM`
       The derivative of the transition dipole moment desymmetrized.

.. index::
   pair: Input; RASSI

.. _UG\:sec\:rassi_input:

Input
-----

This section describes the input to the
:program:`RASSI` program in the |molcas| program system,
with the program name: ::

  &RASSI

When a keyword is followed by additional mandatory lines of input,
this sequence cannot be interrupted by a comment line. The first 4
characters of keywords are decoded. An unidentified keyword makes the
program stop.

.. index::
   pair: Keywords; RASSI

Keywords
........

.. :kword:`CHOLesky`
     :program:`RASSI` will use Cholesky (or RI/DF) representation of the two-electron integrals to compute
     the corresponding contributions to the Fock matrices and to perform the MO integral transformations.
     The default (LK) algorithm is used. The configuration may be tailored using the ChoInput section.
     Default is to not use Cholesky unless the Cholesky (or RI/DF) representation of the two-electron
     integrals has been produced by :program:`SEWARD`.

..   .. xmldoc:: %%Keyword: Cholesky <basic>
                 Use of Cholesky (or RI/DF) representation for the two-electron integrals
                 with default RASSI settings.

.. class:: keywordlist

:kword:`CHOInput`
  This marks the start of an input section for modifying
  the default settings of the Cholesky RASSI.
  Below follows a description of the associated options.
  The options may be given in any order,
  and they are all optional except for
  :kword:`ENDChoinput` which marks the end of the :kword:`CHOInput` section.

  .. xmldoc:: <GROUP MODULE="RASSI" NAME="CHOINPUT" APPEAR="Cholesky input section" KIND="BLOCK" LEVEL="ADVANCED">
              %%Keyword: Choinput <advanced>
              <HELP>
              Manually modify the settings of the Cholesky RASSI.
              </HELP>

  * :kword:`NoLK`
    Available only within ChoInput. Deactivates the "Local Exchange" (LK) screening algorithm :cite:`Aquilante:07a` in computing
    the Fock matrix. The loss of speed compared to the default algorithm can be substantial, especially for electron-rich systems.
    Default is to use LK.

    .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NOLK" APPEAR="Turn Off LK screening" LEVEL="ADVANCED" KIND="SINGLE">
                %%Keyword: NoLK <advanced>
                <HELP>
                Deactivates LK screening.
                </HELP>
                </KEYWORD>

    .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="LOCK" LEVEL="UNDOCUMENTED" KIND="SINGLE" />

  * :kword:`DMPK`
    Available only within ChoInput. Modifies the thresholds used in the LK screening.
    The keyword takes as argument a (double precision) floating point (non-negative) number used
    as correction factor for the LK screening thresholds.
    The default value is 1.0d-1. A smaller value results in a slower but more accurate calculation.

    **Note:** the default choice of the LK screening thresholds is tailored to achieve as much as possible an
    accuracy of the RASSI energies consistent with the choice of the Cholesky decomposition
    threshold.

    .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="DMPK" APPEAR="Damping for LK" LEVEL="ADVANCED" KIND="REAL" EXCLUSIVE="NOLK">
                %%Keyword: DMPK <advanced>
                <HELP>
                Modifies the thresholds used in the LK screening.
                The default value is 1.0d-1. A smaller value results in a slower but more accurate calculation.
                </HELP>
                </KEYWORD>

    .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="ALGORITHM" LEVEL="UNDOCUMENTED" KIND="INT" />

  * :kword:`NODEcomposition`
    Available only within ChoInput. The inactive Exchange contribution to the Fock matrix is computed using inactive canonical orbitals
    instead of (localized) "Cholesky MOs".
    This choice is effective only in combination with the LK screening.
    Default is to use Cholesky MOs. **Note:** the Cholesky MOs in RASSI are computed by decomposing the
    density type supermatrix :math:`\mat{D}=(\mat{C}_A, \mat{C}_B)(\mat{C}_A, \mat{C}_B)^{\text{T}}` where :math:`\mat{C}` is the corresponding canonical
    MOs matrix for the state :math:`A` and :math:`B`.

    .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NODE" APPEAR="Turn Off density decomposition" LEVEL="ADVANCED" KIND="SINGLE">
                %%Keyword: NODE <advanced>
                <HELP>
                The inactive Exchange contribution to the Fock matrix is computed using inactive canonical orbitals
                instead of (localized) "Cholesky MOs".
                </HELP>
                </KEYWORD>

  * :kword:`PSEUdo`
    When computing the coupling between 2 different
    states A and B, only for the first state we use pure Cholesky MOs. The invariance of the Fock matrix
    is then ensured by rotating the orbitals of B according to the orthogonal matrix defined in A
    through the Cholesky localization. These orbitals used for B are therefore called "pseudo Cholesky MOs".

    .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="PSEU" APPEAR="Use PseudoCholesky orbitals" LEVEL="ADVANCED" KIND="SINGLE">
                %%Keyword: PSEU <advanced>
                <HELP>
                The inactive Exchange contribution to the Fock matrix is computed using pseudo Cholesky orbitals.
                </HELP>
                </KEYWORD>

  * :kword:`TIME`
    Activates printing of the timings of each task of the Fock matrix build.
    Default is to not show these timings.

  * :kword:`MEMFraction`
    Set the fraction of memory to use as global Cholesky vector buffer.
    The buffer is filled again for each pair of JobIph files, so it saves no reading of vectors there;
    it is reused only in the monomer runs of the Frenkel exciton protocol (:kword:`MONA`, :kword:`MONB`).
    Default: for serial runs 0.0d0; for parallel runs 0.3d0.

    .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="MEMFRACTION" APPEAR="Cholesky vector buffer fraction" LEVEL="ADVANCED" KIND="REAL">
                %%Keyword: MemFraction <advanced>
                <HELP>
                Fraction of memory used as global Cholesky vector buffer (0.0 for serial
                runs, 0.3 for parallel runs). Available only within ChoInput.
                </HELP>
                </KEYWORD>

    .. xmldoc:: </GROUP>

:kword:`MEIN`
  Demand for printing matrix elements of all selected one-electron
  properties, over the input RASSCF wave functions.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="MEIN" APPEAR="RASSCF matrix elements" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: MEIN <basic>
              <HELP>
              Demand for printing matrix elements of all selected one-electron
              properties, over the input RASSCF wave functions.
              </HELP>
              </KEYWORD>

:kword:`MEES`
  Demand for printing matrix elements of all selected one-electron
  properties, over the spin-free eigenstates.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="MEES" APPEAR="spin-free matrix elements" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: MEES <basic>
              <HELP>
              Demand for printing matrix elements of all selected one-electron
              properties, over the spin-free eigenstates.
              </HELP>
              </KEYWORD>

:kword:`MESO`
  Demand for printing matrix elements of all selected one-electron
  properties, over the spin--orbit states.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="MESO" APPEAR="SO matrix elements" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: MESO <basic>
              <HELP>
              Demand for printing matrix elements of all selected one-electron
              properties, over the spin-orbit states.
              </HELP>
              </KEYWORD>

:kword:`PRPR`
  Write the matrix elements of the spin components over the spin--orbit states to
  the parsable text files :file:`spin-1.txt`, :file:`spin-2.txt` and :file:`spin-3.txt`.
  With :kword:`SPINORBIT`, the matrix elements over the spin--orbit states of the
  selected multipole, velocity and angular momentum properties are also written to
  text files (:file:`dipole-1.txt`, :file:`angmom-1.txt`, etc.). Without
  :kword:`SPINORBIT` the spin--orbit states are the spin components of the
  spin-free states. In hyperfine calculations, the hyperfine matrices over the
  spin--orbit states are also written to text files (:file:`h_FC_<atom>_x.txt`, etc.).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="PRPR" APPEAR="Write SO matrix elements" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: PRPR <advanced>
              <HELP>
              Write the matrix elements of the spin components over the spin-orbit states to
              the text files spin-1.txt, spin-2.txt and spin-3.txt. With SpinOrbit, the
              selected multipole, velocity and angular momentum properties over the spin-orbit
              states are also written to text files (dipole-1.txt, angmom-1.txt, etc.).
              Without SpinOrbit the spin-orbit states are the spin components of the spin-free states.
              In hyperfine calculations, the hyperfine matrices over the spin-orbit states are also
              written to text files (h_FC_atom_x.txt, etc.).
              </HELP>
              </KEYWORD>

  .. :kword:`PRINT`
     Set individual print levels for various subroutines of the code, mainly
     for debugging purposes.
     This keyword requires an entry with number of name,value
     pairs, with the same format as that used for the PROP input. The names
     are subroutine names, and each value is the print level setting for that
     subroutine.

  .. .. xmldoc:: %%Keyword: Print <advanced>
                 Set individual print levels for various subroutines of the code.

:kword:`PROPerty`
  Replace the default selection of one-electron operators, for which
  matrix elements and expectation values are to be calculated, with a
  user-supplied list of operators.

  .. compound::

    From the lines following the keyword the selection list is
    read by the following *FORTRAN* code: ::

      READ({*},{*}) NPROP,(PNAME(I),ICOMP(I),I=1,NPROP)

    NPROP is the number of selected properties, PNAME(I) is a
    character string with the label of this operator on :program:`SEWARD`'s
    one-electron integral file, and ICOMP(I) is the component number.

  The default selection is to use dipole and/or velocity integrals, if
  these are available in the :file:`ONEINT` file. This choice is replaced by the
  user-specified choice if the :kword:`PROP` keyword is used.
  Note that the character strings are read using list directed input and
  thus must be within single quotes, see sample input below.
  For a listing of presently available operators, their labels, and
  component conventions, see
  :program:`SEWARD` program description.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="PROPERTY" APPEAR="Properties" KIND="CUSTOM" LEVEL="BASIC">
              %%Keyword: Property <basic>
              <HELP>
              Enter a user-supplied selection of one-electron operators, for which
              matrix elements and expectation values are to be calculated. Without
              this keyword and list, the default choice is to use every operator,
              for which the one-electron integral file supplies integrals.
              </HELP>
              </KEYWORD>

:kword:`SOCOupling`
  Enter a positive threshold value. Spin--orbit interaction matrix
  elements over the spin components of the spin-free eigenstates
  will be printed, unless smaller than this threshold.
  The value is given in cm\ :math:`^{-1}` units. The keyword is
  ignored unless an SO hamiltonian is actually computed.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="SOCOUPLING" APPEAR="Spin-orbit coupling threshold" KIND="REAL" LEVEL="BASIC">
              %%Keyword: SOCoupling <basic>
              <HELP>
              Enter a positive threshold value. Spin-orbit interaction matrix
              elements over the spin components of the spin-free eigenstates
              will be printed, unless smaller than this threshold.
              The value is given in cm^-1 units. The keyword is ignored unless
              an SO hamiltonian is actually computed.
              </HELP>
              </KEYWORD>

:kword:`SOWT`
  Write the spin-free state weights of each spin--orbit eigenstate to
  ``soweights.txt`` file. Each row contains the spin--orbit
  state index, spin-free state index, spin S, and weight summed over all
  spin projections. Spin-free states are listed in RASSI state order,
  including states with zero weight. Requires a spin--orbit calculation.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="SOWT" APPEAR="Write spin-free state weights" KIND="SINGLE" LEVEL="BASIC">
              %%Keyword: SOWT <basic>
              <HELP>
              Write all spin-free state weights for each spin-orbit eigenstate.
              </HELP>
              </KEYWORD>

:kword:`SOPRoperty`
  Enter a user-supplied selection of one-electron operators, for which
  matrix elements and expectation values are to be calculated over the
  spin--orbit eigenstates. This keyword has no effect unless the
  :kword:`SPIN` keyword has been used. Format: see :kword:`PROP` keyword.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="SOPROPERTY" APPEAR="SO Properties" KIND="CUSTOM" LEVEL="BASIC">
              %%Keyword: SOProperty <basic>
              <HELP>
              Enter a selection of one-electron operators, for which
              matrix elements and expectation values are to be calculated over the
              spin-orbit eigenstates. This keyword has no effect unless the
              SPIN keyword has been used. Format: see PROP keyword.
              </HELP>
              </KEYWORD>

:kword:`SPINorbit`
  Spin--orbit interaction matrix elements will be computed. Provided that
  the :kword:`ONEL` keyword was not used, the resulting Hamiltonian including the
  spin--orbit coupling, over a basis consisting of all the spin components
  of wave functions constructed using the spin-free eigenstates, will be
  diagonalized. NB: For this keyword to have any effect, the SO integrals
  must have been computed by :program:`SEWARD`! See :kword:`AMFI` keyword in :program:`SEWARD` documentation.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="SPIN" APPEAR="spin-orbit calc." KIND="SINGLE" LEVEL="BASIC">
              %%Keyword: Spinorbit <basic>
              <HELP>
              Spin-orbit interaction matrix elements will be computed and the resulting
              Hamiltonian including will be diagonalized.
              NB: For this keyword to have any effect, the SO integrals
              must have been computed by SEWARD (AMFI integrals)!
              </HELP>
              </KEYWORD>

:kword:`ONEL` or :kword:`ONEE`
  The two-electron integral file will not be accessed. No Hamiltonian
  matrix elements will be calculated, and only matrix elements for the
  original RASSCF wave functions will be calculated.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="ONEL" APPEAR="One-electron properties only" KIND="SINGLE" LEVEL="BASIC" ALSO="ONEE">
              %%Keyword: Onel <basic>
              <HELP>
              The two-electron integral file will not be accessed. No hamiltonian
              matrix elements will be calculated. Non-interacting states will not
              be formed.
              </HELP>
              Onee is a valid synonym for this keyword.
              </KEYWORD>

:kword:`J-VAlue`
  For spin--orbit calculations: The output lines
  with energy for each spin--orbit state will be annotated with the
  approximate J (= L + S)  quantum numbers.
  J is a well-defined quantum number only for isolated atoms but approximate
  J-values may be useful also for transition metal complexes, etc.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="J-VALUE" APPEAR="J-Value" KIND="SINGLE" LEVEL="BASIC">
              %%Keyword: J-Value <basic>
              <HELP>
              For spin-orbit calculations: The output lines
              with energy for each spin-orbit state will be annotated with the
              approximate J (= L + S)  quantum numbers.
              </HELP>
              </KEYWORD>

:kword:`OMEGa`
  For spin--orbit calculations: The output lines
  with energy for each spin--orbit state will be annotated with the
  approximate Omega (projection of J) quantum number.
  Omega is a well-defined quantum number only for linear molecules but approximate
  Omega values may be useful also otherwise (similar to J-values).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="OMEGA" APPEAR="Omega-Value" KIND="SINGLE" LEVEL="BASIC">
              %%Keyword: Omega <basic>
              <HELP>
              For spin-orbit calculations: The output lines
              with energy for each spin-orbit state will be annotated with the
              approximate Omega quantum number.
              </HELP>
              </KEYWORD>

:kword:`NROF jobiphs`
  Number of
  :file:`JOBIPH` files used as input. This keyword should be
  followed by the number of
  states to be read from each :file:`JOBIPH`. Further, one line per
  :file:`JOBIPH` is required with a list of the states to be
  read from the particular file. See sample input below.
  Alternatively, the first line can contain the number of :file:`JOBIPH` used
  as input followed by the word "``ALL``", indicating that all states
  will be taken from each file. In this case no further lines are required.
  For :file:`JOBIPH` file names, see the Files section.
  Note: If this keyword is missing, then by default all files named ":file:`JOB001`",
  ":file:`JOB002`", etc. will be used, and all states found on these files will be
  used.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NROFJOBIPHS" APPEAR="Input states from JOBIPHs" KIND="CUSTOM" LEVEL="BASIC" ALSO="NR OF JOBIPHS">
              %%Keyword: NrOf <basic>
              <HELP>
              Number of JOBIPH files used as input, followed by a list of
              the number of states to read from each JOBIPH, and finally,
              for each JOBIPH a list of which states to select.
              </HELP>
              </KEYWORD>

:kword:`SUBSets`
  In many cases, RASSI is used to compute the transition moments between
  a set of initial states (for example the ground state) and a set of final states.
  This keyword allows to restrict the computation of transition moments between the two sets
  and not within each set, thus saving time and reducing the output size.
  This also affects data written to :file:`rassi.h5`.
  The keyword is followed by the index where the two sets split (assuming energy ordering).
  For a calculation between one ground state and several excited states, :kword:`SUBSets` should be 1.
  Default is to compute the transition moments between all states.
  :kword:`SUBS` always refers to the index of the relevant non-relativistic state;
  it is automatically translated to the corresponding SO-coupled state if a SO-RASSI run is performed.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="SUBSETS" APPEAR="Subsets" KIND="INT" LEVEL="BASIC">
              %%Keyword: Subsets <basic>
              <HELP>
              Restricts the computation of transition moments to be only between
              two sets of states, and not also within each set.
              The keyword is followed by the number of states
              in the first set (assuming energy ordering and using non-relativistic states).
              </HELP>
              </KEYWORD>

:kword:`NFINal`
  In cases of spin--orbit coupling and high spin multiplicities (for example in lanthanides),
  the :kword:`SUBSets` keyword alone may not be enough to reduce the computational effort to an acceptable level.
  In this case one can use :kword:`NFINal` to specify the maximum number of SO-coupled states considered
  in the second subset.
  For example, to compute the luminescence between the first quintet state and the seven lower-lying septet multiplets,
  use :kword:`SUBS=7` and :kword:`NFIN=1`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NFINAL" APPEAR="NFinal" KIND="INT" LEVEL="BASIC">
              %%Keyword: NFinal <basic>
              <HELP>
              Restricts the number of final states in connection with the SUBSETS keyword.
              </HELP>
              </KEYWORD>

:kword:`IPHNames`
  Followed by one entry for each :file:`JOBIPH` file to be used, with the
  name of each file. Note: This keyword presumes that the number of
  :file:`JOBIPH` files have already been entered using keyword :kword:`NROF`.
  For default :file:`JOBIPH` file names, see the Files section.
  The names will be truncated to 8 characters and converted to uppercase.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="IPHNAMES" APPEAR="JobIph names" KIND="STRINGS_LOOKUP" SIZE="NROFJOBIPHS" LEVEL="BASIC">
              %%Keyword: IPHNames <basic>
              <HELP>
              Followed by one entry for each JOBIPH file to be used, with the
              name of each file. Note: This keyword presumes that the number of
              JOBIPH files have already been entered using keyword NROF.
              The names will be truncated to 8 characters and converted to uppercase.
              </HELP>
              </KEYWORD>

  .. :kword:`NACMe`
       Switch from calculations of transition dipole moment to calculation of
       non adiabatic coupling constants. Only valid if :file:`MCKINT1` file exist.

       .. .. xmldoc:: %%Keyword: NACM <advanced>
                      For computing non-adiabatic coupling matrix elements. This requires
                      that a MCKINT1 file exist. After this keyword should follow a list
                      of energy shifts, one for each wave function. Such shifts are
                      usually needed in order to ensure that energy crossings occur where
                      they should. Note: this keyword must not precede the NROF input.

:kword:`SHIFt`
  The next entry or entries gives an energy shift for each wave function,
  to be added to diagonal elements of the Hamiltonian matrix.
  This may be necessary e.g. to ensure that an energy crossing occurs
  where it should. NOTE: The number of states must be known
  (See keyword :kword:`NROF`) before this input is read.
  In case the states are not orthonormal, the actual quantity added to
  the Hamiltonian is ``0.5D0*(ESHFT(I)+ESHFT(J))*OVLP(I,J)``. This is necessary
  to ensure that the shift does not introduce artificial interactions.
  :kword:`SHIFT` and :kword:`HDIAG` can be used together.

  .. xmldoc:: %%Keyword: Shift <basic>
              The next entry or entries gives an energy shift for each wave function,
              to be added to diagonal elements of the Hamiltonian matrix.

:kword:`HDIAg`
  The next entry or entries gives an energy for each wave function,
  to replace the diagonal elements of the Hamiltonian matrix.
  Non-orthogonality is handled similarly as for the :kword:`SHIFT` keyword.
  :kword:`SHIFT` and :kword:`HDIAG` can be used together.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="HDIAG" APPEAR="Diagonal elements" KIND="REALS_COMPUTED" SIZE="1" LEVEL="BASIC">
              %%Keyword: HDiag <basic>
              <HELP>
              Enter an energy for each spin-free wave function,
              to replace the diagonal elements of the Hamiltonian matrix.
              For example to use CASPT2 shifted energies in the diagonal.
              </HELP>
              </KEYWORD>

:kword:`NATOrb`
  The next entry gives the number of eigenstates for which natural
  orbitals will be computed. They will be written, formatted, commented,
  and followed by natural occupancy numbers, on one file each state.
  For file names, see the Files section.
  The format allows their use as standard orbital input files to
  other |molcas| programs.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NATORB" APPEAR="Natural Orbitals" KIND="INT" LEVEL="BASIC">
              %%Keyword: NatOrb <basic>
              <HELP>
              Enter the number of eigenstates for which natural orbitals should
              be computed and written to file. These will be written together with
              natural occupation numbers in the usual format used by MOLCAS.
              </HELP>
              </KEYWORD>

:kword:`SONOrb`
  This computes the spin--orbit natural orbitals (SO-NOs) for spin--orbit coupled states.
  performs the transition dipole moment (TDM) partitioning study based on the obtained SO-NTOs.
  It takes an integer number specifying the number of requested SO-NOs, followed by the same number of integers
  specifying the spin--orbit (SO) coupled states.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="SONORB" APPEAR="Spin-orbit natural orbitals" KIND="INTS_COMPUTED" SIZE="1" LEVEL="ADVANCED">
              %%Keyword: SONOrb <advanced>
              <HELP>
              This computes the spin-orbit natural orbitals (SO-NOs) for spin-orbit coupled states.
              </HELP>
              </KEYWORD>

:kword:`BINAtorb`
  The next entry gives the number of transitions for which binatural
  orbitals will be computed. Then a line should follow for each transition,
  with the two states involved. The orbitals and singular values provide a
  singular value decomposition of a transition density matrix :cite:`Malmqvist:2012`.
  The bra and ket orbitals are written followed by the singular values in the
  usual UHF format used by other |molcas| programs.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="BINATORB" APPEAR="Binatural Orbitals" KIND="INTS_COMPUTED" SIZE="2" LEVEL="BASIC">
              %%Keyword: BiNatOrb <basic>
              <HELP>
              Enter the number of transitions, for which binatural orbitals should
              be computed and written to file. Then a line should follow with the two
              states for each transition. The ket and the bra orbitals are written
              followed by the singular values in the the usual format used by MOLCAS.
              </HELP>
              </KEYWORD>

:kword:`NOGUard`
  For each pair of :file:`JOBIPH` files with different orbitals, the CI vectors are transformed to biorthonormal
  orbitals in a sequence of single-orbital steps. If the orbitals of the two files differ too much, digits are lost, and
  small Hamiltonian matrix elements and transition moments between the two files are affected most. RASSI estimates the
  loss as the larger of two numbers: the cancellation in a step (size of the terms over size of their sum), and
  :math:`c/(135\,t^2)`, where :math:`c` is the largest element of the transformed CI vector and :math:`t` the smallest
  diagonal element of the orbital transformation. The second number can be too high if the orbital with the small
  :math:`t` is weakly occupied in both states. RASSI prints a warning when the loss exceeds :math:`10^6`, and stops when it
  exceeds :math:`10^8` (an estimated error of the Hamiltonian matrix elements of about :math:`3\cdot10^{-8}` and
  :math:`3\cdot10^{-6}` au).
  The remedy is a common set of orbitals, e.g. one state-averaged RASSCF over the states, or the second job from the
  orbitals of the first one with :kword:`CIONly`. The opposite order of the two files may also help.
  With :kword:`NOGUard`, RASSI does not stop and only prints the warning.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NOGUARD" APPEAR="No stop on digit loss" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: NOGUard <advanced>
              <HELP>
              Do not stop when digits are lost in the CI transformation to biorthonormal orbitals
              (the orbitals of two JOBIPH files differ too much); print the warning only.
              </HELP>
              </KEYWORD>

:kword:`ORBItals`
  Print out the Molecular Orbitals read from each
  :file:`JOBIPH` file.

  .. xmldoc:: %%Keyword: Orbitals <advanced>
              Print out the molecular orbitals read from each JOBIPH file.

:kword:`OVERlaps`
  Print out the overlap integrals between the various orbital sets.

  .. xmldoc:: %%Keyword: Overlaps <advanced>
              Print out the overlap integrals between the various orbital sets.

:kword:`CIPRint`
  Print out the CI coefficients read from
  :file:`JOBIPH`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="CIPRINT" APPEAR="Print input CI coeff." KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: CIPrint <advanced>
              <HELP>
              Print out the CI coefficients read from JOBIPH.
              </HELP>
              </KEYWORD>

:kword:`THRS`
  The next line gives the threshold for printing CI coefficients. The
  default value is 0.05.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="THRS" APPEAR="Threshold for CI coeff." KIND="REAL" LEVEL="ADVANCED">
              %%Keyword: Thrs <advanced>
              <HELP>
              Enter the threshold for printing CI coefficients. Default 0.05.
              </HELP>
              </KEYWORD>

:kword:`CIH5`
  Add CI coefficients and occupation vectors in Slater determinant basis as well as
  molecular orbitals (both original and biorthonormally transformed) to the HDF5 file.
  If coupled with :kword:`CIPRint` and :kword:`ORBItals` keywords print them also to output file.
  Needed for the interface to :program:`SCAMPI` program.
  Note that it can be enabled only if no more than two :file:`JOBIPH` files are computed at a time.
  The determinants of a :file:`JOBIPH` file are those of its pairs, at their :math:`M_S`
  (:math:`M_S = S` for the original coefficients; for the transformed ones the :math:`M_S` of the pair
  with the other :file:`JOBIPH` file, which is :math:`\min(S_1,S_2)` for different spins).
  The datasets are as long as the largest determinant space at the lowest :math:`M_S`;
  the rows after the determinants of a state are blank (occupations) and zero (coefficients).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="CIH5" APPEAR="Put additional CI info to HDF5" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: CIH5 <advanced>
              <HELP>
              Add CI coefficients and occupation vectors in Slater determinant basis as well as
              molecular orbitals (both original and transformed) to the HDF5 file.
              </HELP>
              </KEYWORD>

:kword:`CILIbrary`
  Select the CI library that computes the transition densities of :program:`RASSI` for the pairs of
  states whose wave functions share one CI graph (the same number of active electrons, spin and RAS
  restrictions): the overlap, the one-body (spin-free and spin) and the two-body transition density
  matrices. The keyword is followed by ``SGUGA`` (the split-graph GUGA library, default) or ``FAROALD``.
  Both give the same results within round-off. The selected library also gives the one-body
  transition spin density of the pairs of spins :math:`S` and :math:`S\pm 1` (the same electrons and RAS
  restrictions; SGUGA through the intermediate states with :math:`N-1` electrons, Faroald from a
  common determinant space), which enters the spin-orbit coupling (:kword:`SPINorbit`). For the pairs
  with :math:`N` and :math:`N-1` electrons the selected library also gives the Dyson orbitals
  (:kword:`DYSOn`) and the Auger (2h1p) amplitudes (:kword:`TDYSOn`), in either order of the
  JobIph files.
  The other pairs (other
  differences in the number of electrons, or different RAS restrictions) use the determinant code of
  :program:`RASSI`. With ``FAROALD`` the CI transformation of these pairs
  to the biorthonormal orbitals is also done by Faroald (otherwise by SGUGA). Since :program:`RASSI` is often called implicitly, the
  default can also be set with the environment variable :variable:`MOLCAS_RASSI_CILIB` (``SGUGA`` or
  ``FAROALD``); the keyword takes precedence.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="CILIBRARY" APPEAR="CI library" KIND="CHOICE" LIST="SGUGA,FAROALD" DEFAULT_VALUE="SGUGA" LEVEL="ADVANCED">
              %%Keyword: CILIbrary <advanced>
              <HELP>
              Select the CI library of the transition densities of RASSI for the pairs of states in one CI
              graph: SGUGA (default) or FAROALD. The default can also be set with the environment variable
              MOLCAS_RASSI_CILIB.
              </HELP>
              </KEYWORD>

:kword:`DIPRint`
  The next entry gives the threshold for printing dipole intensities.
  Default is 1.0D-5.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="DIPR" APPEAR="Threshold dipole intensities" KIND="REAL" MIN_VALUE="0.0" DEFAULT_VALUE="1.0D-5" LEVEL="ADVANCED">
              %%Keyword: DIPR <advanced>
              <HELP>
              Enter the threshold for printing dipole intensities.
              Default is 1.0D-5.
              </HELP>
              </KEYWORD>

:kword:`QIPRint`
  The next entry gives the threshold for printing quadrupole intensities.
  Default is 1.0D-5.
  Will overwrite any value chosen for dipole intensities.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="QIPR" APPEAR="Threshold quadrupole intensities" KIND="REAL" MIN_VALUE="0.0" DEFAULT_VALUE="1.0D-5" LEVEL="ADVANCED">
              %%Keyword: QIPR <advanced>
              <HELP>
              Enter the threshold for printing quadrupole intensities.
              Default is 1.0D-5.
              Will overwrite any value chosen for dipole intensities.
              </HELP>
              </KEYWORD>

:kword:`RSPR`
  The next entry gives the threshold for printing reduced rotatory strength intensities.
  Default is 1.0D-7.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="RSPR" APPEAR="Threshold for reduced rotatory strength intensities" KIND="REAL" MIN_VALUE="0.0" DEFAULT_VALUE="1.0D-7" LEVEL="ADVANCED">
              %%Keyword: RSPR <advanced>
              <HELP>
              Enter the threshold for printing reduced rotatory strength.
              Default is 1.0D-7.
              </HELP>
              </KEYWORD>

:kword:`QIALl`
  Print all quadrupole intensities.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="QIALL" APPEAR="Print all quadrupole intensities" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: QIALL <advanced>
              <HELP>
              Print all quadrupole intensities.
              </HELP>
              </KEYWORD>

:kword:`CD`
  Compute rotatory strengths (for circular dichroism) from the multipole expansion of transition moments.
  The rotatory strengths follow the Rosenfeld convention, :math:`R = \mathrm{Im}(\langle 0|\hat{\mu}|n\rangle\cdot\langle n|\hat{m}|0\rangle)`,
  so that a positive value corresponds to a positive :math:`\Delta\varepsilon = \varepsilon_L-\varepsilon_R`. The same convention is
  used for the rotatory strengths computed with :kword:`TINTensities`.
  When the electric quadrupole integrals are available, the full rotatory strength tensor is computed (see :kword:`DIREction`);
  its quadrupole part is evaluated about the origin of the angular momentum integrals, whatever the origins used in |seward|.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="CD" APPEAR="Circular dichroism" KIND="SINGLE" LEVEL="BASIC">
              %%Keyword: CD <basic>
              <HELP>
              Compute rotatory strengths from the multipole expansion of transition moments.
              </HELP>
              </KEYWORD>

:kword:`TINTensities`
  Activate the computation of transition intensities (oscillator strengths and rotatory strengths) using the
  non-relativistic Hamiltonian with the explicit Coulomb-field vector operator (:math:`A`) in
  the weak field approximation.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="TINT" APPEAR="Transition intensities (exponential)" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: TINTensities <advanced>
              <HELP>
              Activate the computation of transition intensities (oscillator strengths and rotatory strengths) using the
              non-relativistic Hamiltonian with the explicit Coulomb-field vector operator (A) in
              the weak field approximation.
              </HELP>
              </KEYWORD>

:kword:`TIGRoup`
  Group the states close in energy for the purpose of computing transition intensities wi the exponential operator
  (:kword:`TINTensities` keyword). A single wave vector will be used for all transitions to the states in the group.
  This is a good approximation when the energy difference between the states in a group is negligible with respect
  to the energy of the transition. The keyword reads a real value, that is the maximum relative difference for
  transitions in a group with respect to the average energy.
  This keyword requires the use of :kword:`SUBSets` and :kword:`TINTensities`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="TIGROUP" KIND="REAL" LEVEL="ADVANCED" REQUIRE="SUBSETS,TINT">
              %%Keyword: TIGRoup <advanced>
              <HELP>
              Group states close in energy for computing transition intensities with the exponential operator
              (TINTensities keyword). Specify a real value as the grouping threshold, relative to the average
              transition energy to a group. Requires SUBSets and TINTensities.
              </HELP>
              </KEYWORD>

:kword:`IIORder`
  Set the order of the Lebedev grids used in the isotropic integration of transition intensities
  in association with the :kword:`TINT` option. Default value is 5, the maximum is 131.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="IIORDER" APPEAR="Isotropic integration order" KIND="INT" MIN_VALUE="3" MAX_VALUE="131" DEFAULT_VALUE="5" LEVEL="ADVANCED">
              %%Keyword: IIORder <advanced>
              <HELP>
              Set the order of the Lebedev grids used in the isotropic integration of transition intensities
              in association with the TINT option. Default value is 5, the maximum is 131.
              </HELP>
              </KEYWORD>

:kword:`PRRAw`
  Print the raw directions for the exact semi-classical intensities (see the :kword:`TINT` keyword).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="PRRA" APPEAR="Print raw directions" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: PRRAw <advanced>
              <HELP>
              Print the raw directions for the exact semi-classical intensities
              </HELP>
              (see the TINT keyword).
              </KEYWORD>

:kword:`PRWEighted`
  Print the weighted directions for the exact semi-classical intensities (see the :kword:`TINT` keyword).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="PRWE" APPEAR="Print weighted directions" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: PRWEighted <advanced>
              <HELP>
              Print the weighted directions for the exact semi-classical intensities
              </HELP>
              (see the TINT keyword).
              </KEYWORD>

:kword:`DIREction`
  Define the direction of the incident light for which we will
  compute transition moments and oscillator strengths. The keyword
  is followed by an integer :math:`n`, the number of directions,
  and then :math:`n` lines with three real numbers each specifying the direction. The values
  do not need to be normalized.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="DIRECTION" APPEAR="Direction of propagation" KIND="REALS_COMPUTED" SIZE="3" LEVEL="ADVANCED">
              %%Keyword: DIREction <advanced>
              <HELP>
              Define the direction of the incident light for which we will
              compute transition moments and oscillator strengths. The keyword
              is followed by an integer n, the number of directions,
              and then n lines with three real numbers each specifying the direction. The values
              do not need to be normalized.
              </HELP>
              </KEYWORD>

:kword:`POLArization`
  Define the direction of the polarization of the incident light, see :kword:`DIREction`.
  The keyword is followed by three real numbers specifying the components of a vector (not necessarily normalized),
  the polarizarion direction is defined by orthogonalizing this vector with each vector specified in :kword:`DIREction`.
  Currently, this keyword only works with the oscillator strengths computed with the :kword:`TINTensities` keyword.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="POLARIZATION" APPEAR="Direction of polarization" KIND="REALS" SIZE="3" REQUIRE="DIRECTION,TINT" LEVEL="ADVANCED">
              %%Keyword: POLArization <advanced>
              <HELP>
              Define the direction of the polarization of the incident light, see DIREction.
              The keyword is followed by three real numbers specifying the components of a vector (not necessarily normalized),
              the polarizarion direction is defined by orthogonalizing this vector with each vector specified in DIREction.
              Currently, this keyword only works with the oscillator strengths computed with the TINTensities keyword.
              </HELP>
              </KEYWORD>

:kword:`RFPErt`
  :program:`RASSI` will read from :file:`RUNOLD` (if not present defaults to :file:`RUNFILE`) a response field contribution
  and add it to the Fock matrix.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="RFPE" APPEAR="Response field" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: Rfpe <basic>
              <HELP>
              RASSI will read from RUNOLD (if not present defaults to RUNFILE) a response field contribution
              and add it to the Fock matrix.
              </HELP>
              </KEYWORD>

:kword:`HCOM`
  The spin-free Hamiltonian is computed.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="HCOMPUTE" APPEAR="Computed Hamiltonian" KIND="SINGLE" LEVEL="BASIC">
              %%Keyword: HCom <basic>
              <HELP>
              The spin-free Hamiltonian is computed.
              </HELP>
              </KEYWORD>

:kword:`HEXT`
  The spin-free Hamiltonian is read from the input instead of being computed.
  It is read from the following few lines, as a triangular matrix: One element
  of the first row, two from the next, etc., as list-directed input of reals.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="HEXT" APPEAR="External Hamiltonian" KIND="UNKNOWN" LEVEL="ADVANCED">
              %%Keyword: HExt <advanced>
              <HELP>
              The spin-free Hamiltonian is read from the input instead of being computed.
              </HELP>
              It is read from the following entries, as a triangular matrix: One element
              of the first row, two from the next, etc., as list-directed input of reals.
              </KEYWORD>

:kword:`HEFF`
  A spin-free effective Hamiltonian is read from :file:`JOBIPH` instead of being computed.
  It must have been computed by an earlier program. Presently, this is done by
  a multi-state calculation using :program:`CASPT2`. In the future, other programs may add
  dynamic correlation estimates in a similar way. This keyword is not needed if the input
  file is in HDF5 format.
  Note that using :kword:`HEFF` or :kword:`EJOB` can significantly speed up the RASSI job by
  avoiding the explicit computation of the Hamiltonian.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="HEFF" APPEAR="Effective Hamiltonian" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: HEff <advanced>
              <HELP>
              A spin-free effective Hamiltonian is read from JOBIPH instead of being computed.
              It must have been computed by an earlier program. Presently, this is done by
              a multi-state calculation using CASPT2.
              </HELP>
              </KEYWORD>

:kword:`EJOB`
  The spin-free effective Hamiltonian's diagonal is filled with energies
  read from a :file:`JOBIPH` or :file:`JOBMIX` file. If an effective Hamiltonian
  is read (using :kword:`HEFF` or reading from an HDF5 file), the diagonal
  elements are taken from the stored Hamiltonian;
  this can be useful for using the SS-CASPT2 energies from a MS-CASTP2 calculation.
  The off-diagonal elements are approximated as :math:`H_{ij} \approx \frac{1}{2} S_{ij}(H_{ii}+H_{ij})`,
  where :math:`S_{ij}` is the overlap between two states; so if the input states
  are orthogonal, the effective Hamiltonian will be diagonal.
  Note that using :kword:`HEFF` or :kword:`EJOB` can significantly speed up the RASSI job by
  avoiding the explicit computation of the Hamiltonian.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="EJOB" APPEAR="Read energies from file" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: EJob <advanced>
              <HELP>
              The spin-free effective Hamiltonian's diagonal is filled with energies
              read from a JOBIPH or JOBMIX file. Off-diagonal elements are approximated
              from overlaps and diagonal.
              </HELP>
              </KEYWORD>

:kword:`PT2D`
  Adds the first-order CASPT2 corrections of the spin-free transition densities, computed by
  :program:`CASPT2` with the keyword :kword:`TRDM`, to the transition densities of the states of a JobMix file,
  so that all spin-free properties (oscillator and rotatory strengths, etc.) are those of the CASPT2 states to
  first order. Use with :kword:`EJOB` and the JobMix file of the same :program:`CASPT2` run. For job :math:`j`,
  the corrections are read from the file :file:`PT2TDnnn` (:math:`nnn = j`, as :file:`JOBnnn`); with a single job and
  no :file:`PT2TD001`, from :file:`$Project.PT2TDM`. Spin densities, and so the spin--orbit coupling, stay at
  the CASSCF level. A job without a file stays at the zeroth order; at least one file must exist. No symmetry
  (C1), checked at input.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="PT2D" APPEAR="CASPT2 transition densities" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: PT2D <advanced>
              <HELP>
              Add the first-order CASPT2 corrections of the spin-free transition densities
              (CASPT2 keyword TRDM; files PT2TDnnn or $Project.PT2TDM) to those of the JobMix states.
              </HELP>
              </KEYWORD>

:kword:`TOFIle`
  Signals that a set of files with data from :program:`Rassi` should be
  created. This keyword is necessary if :program:`QmStat` is to be run
  afterwards.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="TOFILE" APPEAR="Data to file" KIND="SINGLE" LEVEL="BASIC">
              %%Keyword: TOfile <basic>
              <HELP>
              Signals that a set of files with data from Rassi should be
              created. This keyword is necessary if QmStat is to be run
              afterwards.
              </HELP>
              </KEYWORD>

:kword:`XVIN`
  Demand for printing expectation values of all selected one-electron
  properties, for the input RASSCF wave functions.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="XVIN" APPEAR="input expectation values" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: XVIN <basic>
              <HELP>
              Demand printing expectation values of all selected one-electron
              properties, for the input RASSCF wave functions.
              </HELP>
              </KEYWORD>

:kword:`XVES`
  Demand for printing expectation values of all selected one-electron
  properties, for the spin-free eigenstates.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="XVES" APPEAR="spin-free expectation values" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: XVES <basic>
              <HELP>
              Demand printing expectation values of all selected one-electron
              properties, for the spin-free eigenstates.
              </HELP>
              </KEYWORD>

:kword:`XVSO`
  Demand for printing expectation values of all selected one-electron
  properties, for the spin--orbit states.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="XVSO" APPEAR="spin-orbit expectation values" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: XVSO <basic>
              <HELP>
              Demand printing expectation values of all selected one-electron
              properties, for the spin-orbit states.
              </HELP>
              </KEYWORD>

:kword:`EPRG`
  This computes the g matrix and principal g values for the
  states lying within the energy range supplied on the next line.
  A value of 0.0D0 or negative will select only the ground state,
  a value E will select all states within energy E of the ground state.
  The states should be ordered by increasing energy in the input.
  The angular momentum and spin--orbit coupling matrix elements
  need to be available (use keywords :kword:`SPIN` and :kword:`PROP`).
  For a more detailed description see ref :cite:`EPRG:2008`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="EPRG" APPEAR="EPR g Matrix" KIND="REAL" LEVEL="ADVANCED" REQUIRE="SPIN">
              %%Keyword: EPRg <advanced>
              <HELP>
              This computes the g matrix and principal g values for the
              states lying within the energy range supplied on the next line.
              A value of 0.0D0 or negative will select only the ground state,
              a value E will select all states within energy E of the ground state.
              The states should be ordered by increasing energy in the input.
              The angular momentum and spin-orbit coupling matrix elements
              need to be available (use keywords SPIN and PROP).
              </HELP>
              </KEYWORD>

:kword:`MAGN`
  This computes the magnetic moment and magnetic susceptibility.
  On the next two lines you have to provide the magnetic field and
  temperature data. On the first line put the number of magnetic
  field steps, the starting field (in tesla), size of the steps (in tesla),
  and an angular resolution for sampling points in case of powder magnetization
  (for a value of 0.0d0 the powder magnetization is deactivated).
  The second line reads the number of temperature steps, the starting
  temperature (K), and the size of the temperature steps (K).
  The angular momentum and spin--orbit coupling matrix elements
  need to be available (use keywords :kword:`SPIN` and :kword:`PROP`).
  For a more detailed description see ref :cite:`MAGN:2009`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="MAGN" APPEAR="Magnetism" KIND="REAL" LEVEL="ADVANCED" REQUIRE="SPIN">
              %%Keyword: Magnetic properties <advanced>
              <HELP>
              This computes the magnetic moment and magnetic susceptibility.
              On the next two lines you have to provide the magnetic field and
              temperature data. On the first line put the number of magnetic
              field steps, the starting field (in tesla), size of the steps (in tesla),
              and an angular resolution for sampling points in case of powder magnetization
              (for a value of 0.0d0 the powder magnetization is deactivated).
              The second line reads the number of temperature steps, the starting
              temperature (K), and the size of the temperature steps (K).
              The angular momentum and spin-orbit coupling matrix elements
              need to be available (use keywords SPIN and PROP).
              For a more detailed description see J. Phys. Chem. A 113 6149.
              </HELP>
              </KEYWORD>

:kword:`HOP`
  Enables a trajectory surface hopping (TSH) algorithm which allow
  non-adiabatic transitions between electronic states during molecular
  dynamics simulation with :program:`DYNAMIX` program. The algorithm
  computes the scalar product of the amplitudes of different
  states in two consecutive steps. If the scalar product
  deviates from the given threshold a transition between the states
  is invoked by changing the root for the gradient computation.
  The current implementation is working only with SA-CASSCF.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="HOP" APPEAR="Trajectory surface hopping algorithm" KIND="SINGLE" EXCLUDE="TRACK" LEVEL="ADVANCED">
              %%Keyword: Hop <advanced>
              <HELP>
              Allows transitions between electronic states during molecular
              dynamics simulations.
              </HELP>
              </KEYWORD>

:kword:`STOVerlaps`
  Computes only the overlaps between the input states.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="STOV" APPEAR="State overlaps" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: StOverlaps <advanced>
              <HELP>
              Computes only the overlaps between the input states.
              </HELP>
              </KEYWORD>

:kword:`TRACk`
  Tries to follow a particular root during an optimization.
  Needs two :file:`JOBIPH` files (see :kword:`NrOfJobIphs`) with the same
  number of roots. The first file corresponds to the current iteration,
  the second file is the one from the previous iteration (taken as a reference).
  With this keyword :program:`RASSI` selects the root from the first :file:`JOBIPH`
  with highest overlap with the root that was selected in the previous
  iteration. It also needs :kword:`MDRlxRoot`, rather than :kword:`RlxRoot`,
  to be specified in :program:`RASSCF`.
  No other calculations are done by :program:`RASSI` when :kword:`Track`
  is specified.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="TRACK" APPEAR="Track root" KIND="SINGLE" EXCLUDE="HOP" LEVEL="ADVANCED">
              %%Keyword: Track <advanced>
              <HELP>
              Tries to follow a particular root during an optimization.
              </HELP>
              </KEYWORD>

:kword:`DQVD`
  Perfoms DQΦ diabatization :cite:`Hoyer:2014fk` by using properties that are computed with :program:`RASSI`.
  Seven properties must be computed with RASSI in order for this keyword to work
  (:math:`x`, :math:`y`, :math:`z`, :math:`xx`, :math:`yy`, :math:`zz`, :math:`1/r`), they will be automatically selected with the default input
  if the corresponding integrals are available (see keywords :kword:`MULT` and :kword:`EPOT` in :program:`GATEWAY`).
  At present, this keyword also requires :kword:`ALPHa` and :kword:`BETA`, where
  :kword:`ALPHa` is the parameter in front of :math:`rr` and :kword:`BETA` is the parameter
  in front of :math:`1/r`. When :kword:`ALPHa` and :kword:`BETA` are equal to zero, this
  method reduces to Boys localized diabatization :cite:`Subotnik:2008fk`.
  At present, this method only works for one choice of origin for each quantity.

  .. See Test/input/test393.input for an example.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="DQVD" APPEAR="DQV diabatization" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: DQVD <advanced>
              <HELP>
              Diabatizes by using dipole, quadrupole, and/or electrostatic potential.
              </HELP>
              </KEYWORD>

:kword:`ALPHa`
  :kword:`ALPHa` is the prefactor for the quadrupole term in DQΦ diabatization. This
  keyword must be used in conjunction with :kword:`DQVD` and :kword:`BETA`. You must
  specify a real number (e.g. :math:`\alpha = 1.0` not :math:`\alpha = 1`).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="ALPHA" APPEAR="Alpha parameter" KIND="REAL" LEVEL="ADVANCED" REQUIRE="DQVD">
              %%Keyword: Alpha <advanced>
              <HELP>
              Alpha parameter in front of the quadrupole term for DQΦ diabatization.
              </HELP>
              </KEYWORD>

:kword:`BETA`
  :kword:`BETA` is the prefactor for the electrostatic potential term in DQΦ diabatization. This
  keyword must be used in conjunction with :kword:`DQVD` and :kword:`ALPHa`. You must
  specify a real number (e.g. :math:`\beta = 1.0` not :math:`\beta = 1`).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="BETA" APPEAR="Beta parameter" KIND="REAL" LEVEL="ADVANCED" REQUIRE="DQVD">
              %%Keyword: Beta <advanced>
              <HELP>
              Beta parameter in front of the electrostatic potential term for DQΦ diabatization.
              </HELP>
              </KEYWORD>

:kword:`TRDI`
  Prints out the components and the module of the transition dipole
  vector. Only vectors with sizes large than 1.0D-4 a.u. are printed.
  See also the :kword:`TDMN` keyword.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="TRDI" APPEAR="Transition dipole" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: TRDI <advanced>
              <HELP>
              Prints out the components and the size of the transition dipole
              vector. Only vectors with sizes large than 1.0D-4 a.u. are printed.
              See also the TDMN keyword.
              </HELP>
              </KEYWORD>

:kword:`TRDC`
  Prints out COMPLEX valued components of the transition dipole vector
  for spin--orbit calculations,
  otherwise functionally equivalent to :kword:`TRDI` and :kword:`TDMN`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="TRDC" APPEAR="Transition dipole" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: TRDC <advanced>
              <HELP>
              Prints out COMPLEX valued components of the transition dipole vector for spin-orbit calculations,
              otherwise functionally equivalent to TRDI TDMN.
              </HELP>
              </KEYWORD>

:kword:`TDMN`
  Prints out the components and the module of the transition dipole
  vector. On the next line, the minimum size, in a.u., for the dipole
  vector to be printed must be given.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="TDMN" APPEAR="Transition dipole threshold" KIND="REAL" LEVEL="ADVANCED" REQUIRE="TRDI">
              %%Keyword: TDMN <advanced>
              <HELP>
              Prints out the components and the module of the transition dipole
              vector. On the next line, the minimum size, in a.u., for the dipole
              vector to be printed must be given.
              </HELP>
              </KEYWORD>

:kword:`TRD1`
  Prints the 1-electron (transition) densities to ASCII files and to
  the HDF5 file :file:`rassi.h5`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="TRD1" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: TRD1 <advanced>
              <HELP>
              Prints the 1-electron (transition) densities to ASCII files and to
              the HDF5 file rassi.h5.
              </HELP>
              </KEYWORD>

:kword:`TRD2`
  Prints the 1-/2-electron (transition) densities to ASCII files.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="TRD2" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: TRD2 <advanced>
              <HELP>
              Prints the 1-/2-electron (transition) densities to ASCII files.
              </HELP>
              </KEYWORD>

:kword:`TDM`
  If this keyword is given, and if HDF5 support is enabled, the 1-electron transition
  (spin) density matrix between every pair of states in the current calculation will be computed
  and stored in the HDF5 file (use :kword:`SUBSets` to restrict to a subset of states).
  Use this to prepare :program:`WFA` runs or visualisation with Pegamoid.

  .. xmldoc:: <KEYWORD MODULE="RASSCF" NAME="TDM" LEVEL="BASIC" APPEAR="Transition density matrices" KIND="SINGLE">
              %%Keyword: TDM <basic>
              <HELP>
              Compute and save transition density matrices. Requires HDF5.
              </HELP>
              </KEYWORD>

:kword:`DYSOn`
  Enables calculation of Dyson amplitudes (an approximation of photo-electron intensities) between states that differ by exactly one in their number of electrons. Dyson amplitudes are correctly obtained from a biorthonormally transformed orbital sets as described in :cite:`Tenorio:2022molecules`.

  Calculations are performed for spin-free states, and for spin--orbit coupled states if the keyword :kword:`SPINorbit` has also been specified. Note that spin--orbit coupled amplitudes are per default obtained from an approximation where a transformation is applied directly to the spin-free amplitudes rather than the Dyson orbitals, which may severly impact the accuracy. For a complete calculation also for spin--orbit states see the :kword:`DYSExport` keyword.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="DYSON" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: DYSON <advanced>
              <HELP>
              Enables calculation of Dyson amplitudes (an approximation of photo-electron intensities) between states that differ by exactly one in their number of electrons.
              </HELP>
              </KEYWORD>

:kword:`DYSExport`
  Requires the :kword:`DYSOn` keyword and enables exportation of Dyson orbitals (from which Dyson amplitudes are obtained). The next line specifies the number (starting from the first) of spin-free and spin--orbit states (two numbers, both mandatory) for which the exportation will be done. Note that the ordering of spin-free states depends on the ordering of JOBfiles, whereas spin--orbit states are always energy ordered.

  Dyson amplitudes for the spin--orbit states are here correctly obtained from a transformation of the Dyson orbitals (as opposed to the amplitudes, see :kword:`DYSOn` keyword), but only for the specified number of initial states. Note that this calculation may be time consuming, i.e. the number of initial states should be limited.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="DYSEXPORT" KIND="INTS" SIZE="2" LEVEL="ADVANCED">
              %%Keyword: DYSEXPORT <advanced>
              <HELP>
              Requires the DYSOn keyword and enables exportation of Dyson orbitals (from which Dyson amplitudes are obtained). The next line specifies the number (starting from the first) of spin-free and spin-orbit states (two numbers, both mandatory) for which the exportation will be done. Note that the ordering of spin-free states depends on the ordering of JOBfiles, whereas spin-orbit states are always energy ordered.
              </HELP>
              </KEYWORD>

:kword:`DCHS`
  Computes spectral intensity of double-core hole states similar to Dyson norm (see :cite:`Tenorio:2021jcp`).
  Double core hole wave functions are generated with the DEXS keyword on RASSCF input (See :kword:`DEXS` keyword).
  The next line specifies the orbital number of the double-core hole (normally it is 1, that is, the first active orbital).
  The pair amplitudes :math:`\langle N-2|a_{i\alpha} a_{i\beta}|N\rangle` come from the CI library of :kword:`CILIbrary`.
  The JobIph files with :math:`N` and :math:`N-2` electrons may come in either order.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="DCHS" KIND="INT" LEVEL="ADVANCED">
              %%Keyword: DCHS <advanced>
              <HELP>
              Computes spectral intensity of double-core hole states.
              </HELP>
              </KEYWORD>

:kword:`TDYSOn`
  Prints Auger density matrices to ASCII files (see :cite:`Tenorio:2022jctc`). Required to run :program:`Auger-OCA` program found in the :file:`Tools/` folder.
  Requires the :kword:`DYSOn` keyword.
  It starts by an integer number specifying the number of scattering centers, followed by the same number of lines. Each line contains strings with the type of Auger scattering centers. An example for the computation of Auger matrix elements of carbon K-edge is "TDYS = 1; C 1s".
  The amplitudes :math:`\sum_\sigma \langle N-1|a^\dagger_{i\sigma} a_{l\tau} a_{j\sigma}|N\rangle` come from the
  CI library of :kword:`CILIbrary`. The JobIph files with :math:`N` and :math:`N-1` electrons may come in
  either order; each file starts with the state with :math:`N-1` electrons and its orbitals (CMO1).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="TDYS" KIND="STRINGS" SIZE="2" LEVEL="ADVANCED">
                   %%Keyword: TDYSOn <advanced>
              <HELP>
              Enables saving Auger density matrices to ASCII files.
              </HELP>
              </KEYWORD>

:kword:`RHODyn`
  Required to run :program:`RHODYN` program. Enable saving pure spin--orbit coupling Hamiltonian and SO Dyson amplitudes (not squared!) to HDF5 file of :program:`RASSI`.
  Keywords :kword:`SPINorbit`, :kword:`MESO`, :kword:`XVES`, :kword:`XVSO`, :kword:`DYSOn` are required to print corresponding properties.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="RHOD" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: RHODyn <advanced>
              <HELP>
              Enables saving V_SOC and Dyson amplitudes to HDF5.
              </HELP>
              </KEYWORD>

:kword:`NTOCalc`
  Enables natural transition orbital (NTO) calculation of two states from two :file:`JobIph` files (which can be identical to each other).
  The NTO calculations can be performed for states with different spatial symmetries.
  To perform an NTO calculation, two :file:`JobIph` files, which by convention are named :file:`JOB001` and :file:`JOB002`, are needed. Since NTO calculations are performed usually between the ground state and an excited state, :file:`JOB001` is used to provide the information for the ground state, and :file:`JOB002` is used to provide the information for excited states. This way of storing information was chosen so that NTO calculations can be performed either for states with the same symmetry or states with different symmetries, but in the former case, if two states are obtained in a single SA-CASSCF or SA-RASSCF calculation, one may make a copy of the :file:`JobIph` file to get the second :file:`JobIph` file. The two states are specified in the keyword :kword:`NROF` to tell the program for which two states the NTO calculation is to be performed.
  The NTO files are named as :file:`$Project.NTOrb.SF.I_J.Spin.NTOType`, which has the same format as :file:`.ScfOrb` or :file:`.RasOrb`, where :file:`Spin` is `a` for alpha NTOs and `b` for beta NTOs, and where :file:`I` and :file:`J` are the RASSI states between which the NTOs are calculated, and where :file:`NTOType` is `PART` for particle NTOs and `HOLE` for hole NTOs. In addition, Molden files for the orbitals named :file:`$Project.nto.molden.SF.I_J.Spin.NTOType` are also generated.
  One may search for ``Nr of states`` in the RASSI part of the output and the three lines after this information tell the correspondence of the RASSI states (in the line starting with ``State:``) with the actual states (in the line starting with ``Root nr:``) in each :file:`JobIph` file (in the line starting with ``JobIph:``). If the states for which the NTO calculation is performed are singlets, only the alpha NTOs are printed out.
  For more information and examples of this method, please refer to the Minnesota OpenMolcas webpage\ [#fn1]_.

  .. [#fn1] https://comp.chem.umn.edu/openmolcas/

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NTOC" APPEAR="Natural transition orbitals" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: NTOC <advanced>
              <HELP>
              Enables natural transition orbital calculation from two JobIph files.
              </HELP>
              </KEYWORD>

:kword:`SONT`
  This computes the spin--orbit natural transition orbitals (SO-NTOs) for two spin--orbit coupled states, and it also
  performs the transition dipole moment (TDM) partitioning study based on the obtained SO-NTOs. It starts by an integer number
  specifying the number of requested SO-NTO pairs, followed by the same number of lines. Each line contains two integers
  for the two spin--orbit (SO) coupled states. An input example has been shown below.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="SONT" APPEAR="Spin-orbit natural transition orbitals" KIND="INTS_COMPUTED" SIZE="2" LEVEL="ADVANCED">
              %%Keyword: SONT <advanced>
              <HELP>
              This computes the spin-orbit natural transition orbitals (SO-NTOs) for two spin-orbit coupled states, and it also
              performs the transition dipole moment (TDM) partitioning study based on the obtained SO-NTOs.
              </HELP>
              </KEYWORD>

:kword:`ARGU`
  This minimizes the imaginary component of the calculated SO-NTOs.
  The keyword :kword:`SONT` is needed.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="ARGU" APPEAR="Argument Phi" KIND="SINGLE" LEVEL="ADVANCED" REQUIRE="SONT">
              %%Keyword: ARGU <advanced>
              <HELP>
              This minimizes the imaginary component of the calculated SO-NTOs. The SO-NTOs are required (use keyword SONT).
              </HELP>
              </KEYWORD>

:kword:`HFCOp`
  This keyword is used to calculate effective hyperfine hamiltonian with root-mean-square nuclear spin states.

  By default, when :kword:`HFCOp` is present, the :program:`SEWARD` module provides the isotopic mass to match nuclear spin, and g-factor for specific isotopes in spin database.

  The hamiltonian will be saved to :file:`RASSI.h5` and :file:`h_RMS.txt`

  Keyword requirements are the same as :kword:`HFCAt` (see below).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="HFCOP" APPEAR="Hyperfine RMS Hamiltonian" KIND="SINGLE" LEVEL="ADVANCED">
              %%Keyword: HFCOp <advanced>
              <HELP>
              Calculate effective hyperfine hamiltonian.
              </HELP>
              </KEYWORD>


:kword:`HFCAt`
  This keyword specifies the atoms for which the hyperfine coupling constants be calculated.

  The first line specifies the number of atoms. The second line lists them. Here is an example ::

    HFCAt
    2
    1 2

  Alternatively, the keyword "all" (single line) may be used to include every atom ::

    HFCAt
    all

  To convert isotropic values to MHz, the nuclear g-factors of the corresponding atoms could be defined by specifying one of the following keywords: :kword:`NMASs` or :kword:`NSPIn` or :kword:`GNUC` and/or :kword:`HISO`.

  By default, most-abudance nonzero nuclear g-factor will be selected if all keywords :kword:`NMASs`, :kword:`NSPIn`, :kword:`GNUC` are absent.

  Keywords :kword:`AMFI`, :kword:`RX2C`, :kword:`MXTC` (in :program:`SEWARD`) and :kword:`SPINorbit` (in :program:`RASSI`) are required for the current implementation (SO-X2C) :cite:`Feng_JChemTheoryComput_Electron_2021`.

  To obtain results in the non-relativistic limit, users can set :kword:`CLIGht` in :program:`SEWARD` to a large value (e.g., :math:`10^{6}`).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="HFCAT" APPEAR="HFC Atoms" KIND="INTS_COMPUTED" SIZE="1" LEVEL="ADVANCED">
              %<ALTERNATE KIND="CHOICE" LIST="all" />
              %Keyword: HFCAt <advanced>
              <HELP>
              Atoms to calculate A_tensor in EPR spectra.
              </HELP>
              </KEYWORD>

:kword:`NMASs`
  This keyword specifies the mass numbers (integers, protons + neutrons) of :math:`N` atoms (:math:`N` defined by :kword:`HFCAt`).

  For example, :math:`\ce{HgF}` (:math:`\ce{^{199}Hg}`, :math:`\ce{^{19}F}`) can be specified as ::

    NMASs
    199 19

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NMASS" APPEAR="Nuclear Masses" KIND="INTS_LOOKUP" SIZE="ANY" LEVEL="ADVANCED" REQUIRE="HFCAT.OR.HFCOP" EXCLUSIVE="NSPIN,GNUC">
              %%Keyword: NMASs <advanced>
              <HELP>
              Nuclear masses of the HFC atoms.
              </HELP>
              </KEYWORD>

:kword:`NSPIn`
  This keyword specifies the nuclear spins of :math:`N` atoms (:math:`N` defined by :kword:`HFCAt`).

  For example, both :math:`\ce{^{199}Hg}` and :math:`\ce{^{19}F}` have spins of :math:`1/2`, which can be specified as ::

    NSPIn
    0.5 0.5

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NSPIN" APPEAR="Nuclear Spins" KIND="REALS_LOOKUP" SIZE="ANY" REQUIRE="HFCAT.OR.HFCOP" LEVEL="ADVANCED">
              %%Keyword: NSPIn <advanced>
              <HELP>
              Nuclear spins of the HFC atoms.
              </HELP>
              </KEYWORD>

:kword:`GNUC`
  This keyword specifies the nuclear g-factors of :math:`N` atoms (:math:`N` defined by :kword:`HFCAt`).

  Because the g-factor can vary depending on the measurement method, we recommend using :kword:`NMASs` or :kword:`NSPIn` values to define isotopes.

  To use a custom g-factor (for a hypothetical isotope or a value from new experiments), use the :kword:`HISO` keyword to bypass database matching.


  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="GNUC" APPEAR="Nuclear g-factors" KIND="REALS_LOOKUP" SIZE="ANY" REQUIRE="HFCAT.OR.HFCOP" LEVEL="ADVANCED">
              %%Keyword: GNUC <advanced>
              <HELP>
              Nuclear g-factor of the atoms.
              </HELP>
              </KEYWORD>

:kword:`DAUG`
  This keyword disables the feature that automatically selects the most abundant isotope with a nonzero nuclear g-factor,
  indicating nonzero hyperfine coupling. Isotope information will be obtained from :program:`SEWARD` or :program:`GATEWAY` using the :kword:`ISOT` keyword.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="DAUG" APPEAR="Disable autoselect nonzero g-factors" KIND="SINGLE" REQUIRE="HFCAT" LEVEL="ADVANCED">
              %%Keyword: DAUG <advanced>
              <HELP>
              Disable auto-selection of nonzero g-factor.
              </HELP>
              </KEYWORD>

:kword:`HISO`
  This feature allows the program to use custom nuclear g-factors and spins without verifying if they correspond to real isotopes in the spin database.

  Including the single keyword :kword:`HISO` marks all atoms as hypothetical isotopes.

  To mix real and hypothetical isotopes, you can define specific hypothetical ones using the following format ::

    HISO
    2
    1      0.5    0.314
    2      3.5    0.790

    *Atom  NSpin  GNuc

  The first line after HISO specifies the number of hypothetical isotopes. Subsequent lines follow the format: Atom Spin gFactor

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="HISO" APPEAR="Hypothetical Isotopes" KIND="SINGLE" REQUIRE="HFCAT.OR.HFCOP" LEVEL="ADVANCED">
              %<ALTERNATE KIND="REALS_COMPUTED" SIZE="3" />
              %%Keyword: HISO <advanced>
              <HELP>
              Hypothetical isotopes.
              </HELP>
              </KEYWORD>

:kword:`DETH`
  This keyword sets the energy threshold for degenerate states in atomic units.
  The default value is :math:`10^{-6}`.


  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="DETH" APPEAR="Degenerate Energy Threshold" KIND="REAL" LEVEL="ADVANCED">
              %%Keyword: DETH <advanced>
              <HELP>
              Energy threshold for degenerate states in atomic units.
              </HELP>
              </KEYWORD>

:kword:`NCOU`
  When :kword:`COUP` is absent, this keyword enforces degeneracy among the first ``NCOUP`` lowest-energy states by shifting their energies to the ground state level.

  In case :kword:`COUP` is present, a set of arbitrary states will be listed by :kword:`COUP` keyword.


  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NCOU" APPEAR="Number of Coupling States" KIND="INT" LEVEL="ADVANCED">
              %%Keyword: NCOU <advanced>
              <HELP>
              Treating first NCOUP lowest-energy states as degenerate ground states.
              </HELP>
              </KEYWORD>

:kword:`COUP`
  This keyword defines a set of ``NCOUP`` states to share the same energy by shifting their energies to the ground state level.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="COUP" APPEAR="List of Coupling States" KIND="INTS_LOOKUP" SIZE="NCOU" LEVEL="ADVANCED">
              %%Keyword: COUP <advanced>
              <HELP>
              A set of NCOUP states to share the same energy by shifting their energies.
              </HELP>
              </KEYWORD>

:kword:`NMRAt`
  This keyword Specify the atoms for which to calculate the pNMR tensors (Curie and Linear Response terms).
  The :kword:`NMRTemp` keyword is required to define the temperature.

  The first line specifies the number of atoms. The second line lists them. Here is an example ::

    NMRAt
    2
    1 2

  Alternatively, the keyword "all" (single line) may be used to include every atom ::

    NMRAt
    all

  Keywords :kword:`AMFI`, :kword:`RX2C`, :kword:`MXTC` (in :program:`SEWARD`) and :kword:`SPINorbit` (in :program:`RASSI`) are required for the current implementation (SO-X2C) :cite:`Feng_JChemTheoryComput_Electron_2021`.

  To obtain results in the non-relativistic limit, users can set :kword:`CLIGht` in :program:`SEWARD` to a large value (e.g., :math:`10^{6}`).

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NMRAT" APPEAR="pNMR Atoms" KIND="INTS_COMPUTED" SIZE="1" REQUIRE="SPIN" LEVEL="ADVANCED">
              %<ALTERNATE KIND="CHOICE" LIST="all" />
              %%Keyword: NMRAt <advanced>
              <HELP>
              Atoms to calculate pNMR tensors.
              </HELP>
              </KEYWORD>

:kword:`NMRTemp`
  This keyword defines the temperatures (kelvin) for pNMR tensors. It requires three values: ``TMin``, ``TMax``, and the number of steps. For example: ::

    NMRTemp
    270.0 330.0 3

  This input will generate 3 temperature values: 270, 300 and 330 K

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="NMRTEMP" APPEAR="Temperature grid for pNMR tensors" KIND="REALS_LOOKUP" REQUIRE="NMRAT" LEVEL="ADVANCED">
              %%Keyword: NMRTemp <advanced>
              <HELP>
              Temperature grid for pNMR tensors.
              </HELP>
              </KEYWORD>


:kword:`MONA`
  This keyword indicates that the current :program:`RASSI` section belongs to monomer A of a Frenkel exciton calculation
  (see :numref:`UG:sec:rassi_exciton`). Monomer A is the one whose geometry is given first in the two dimer calculations.
  The dimer calculation that precedes this section must have monomer A as ghost (``BSSE=1``).
  The keyword activates :kword:`TRD1`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="MONA" APPEAR="Monomer A" KIND="SINGLE" EXCLUSIVE="MONB" LEVEL="BASIC">
              %%Keyword: MONA <basic>
              <HELP>
              Indicates that monomer A was calculated in the respective RASSI section.
              </HELP>
              </KEYWORD>

:kword:`MONB`
  This keyword indicates that the current :program:`RASSI` section belongs to monomer B of a Frenkel exciton calculation
  (see :numref:`UG:sec:rassi_exciton`). Monomer B is the one whose geometry is given second in the two dimer calculations.
  The dimer calculation that precedes this section must have monomer B as ghost (``BSSE=2``).
  The keyword activates :kword:`TRD1`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="MONB" APPEAR="Monomer B" KIND="SINGLE" EXCLUSIVE="MONA" LEVEL="BASIC">
              %%Keyword: MONB <basic>
              <HELP>
              Indicates that monomer B was calculated in the respective RASSI section.
              </HELP>
              </KEYWORD>

:kword:`EXCItonics`
  This keyword initiates the calculation of the Frenkel exciton coupling elements between two monomers, the excitonic eigenvectors, eigenenergies and the absorption spectrum.
  Has to be put in the second :program:`RASSI` section of the Frenkel exciton protocol, together with :kword:`MONA` or :kword:`MONB`.
  Without :kword:`P1EX` and :kword:`KCOUl` only the Coulomb interaction between the monomers is included.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="EXCITONICS" APPEAR="Exciton calculation" KIND="SINGLE" LEVEL="BASIC">
              %%Keyword: EXCI <basic>
              <HELP>
              Starts the calculation of properties needed for the Frenkel exciton absorption spectrum.
              </HELP>
              </KEYWORD>

:kword:`P1EX`
  Includes all exchange and overlap terms with a single exchange of electrons between the monomers in the Frenkel Hamiltonian, which is
  transformed to an orthogonal basis up to second order in the intermolecular overlap.
  Must be given in the :program:`RASSI` sections of both monomers, and requires the keyword :kword:`EXOE` in :program:`SEWARD` for the dimer.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="P1EX" APPEAR="Exciton exchange and overlap" KIND="SINGLE" LEVEL="BASIC">
              %%Keyword: P1EX <basic>
              <HELP>
              Includes all single-exchange and overlap terms in the Frenkel Hamiltonian. To be given for both monomers.
              Requires the keyword EXOE in SEWARD for the dimer.
              </HELP>
              </KEYWORD>

:kword:`KCOUl`
  Adds only the exchange integral contribution to the Coulomb interaction in the Frenkel Hamiltonian; the product states are treated as orthogonal.
  Must be given in the :program:`RASSI` sections of both monomers, and requires the keyword :kword:`EXOE` in :program:`SEWARD` for the dimer.
  If both :kword:`P1EX` and :kword:`KCOUl` are given, the two Hamiltonians are computed and diagonalized one after the other.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="KCOUL" APPEAR="Exciton exchange only" KIND="SINGLE" LEVEL="BASIC">
              %%Keyword: KCOU <basic>
              <HELP>
              Adds only the exchange integral contribution to the Coulomb interaction in the Frenkel Hamiltonian.
              To be given for both monomers. Requires the keyword EXOE in SEWARD for the dimer.
              </HELP>
              </KEYWORD>

:kword:`SIZE`
  Enforces size consistency of the Frenkel Hamiltonian: the matrix elements between the product of the two monomer
  ground states and the excited product states are set to zero.
  It only has an effect in the :program:`RASSI` section with :kword:`EXCItonics`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="SIZE" APPEAR="Size-consistent excitons" KIND="SINGLE" REQUIRE="EXCITONICS" LEVEL="ADVANCED">
              %%Keyword: SIZE <advanced>
              <HELP>
              Removes the coupling between the ground state and the excited product states in the Frenkel Hamiltonian.
              </HELP>
              </KEYWORD>

:kword:`SAPT`
  Prints, for each coupling element, the first-order exchange energy of symmetry-adapted perturbation theory (SAPT)
  in the :math:`S^2` approximation, :math:`E^{(10)}_\text{exch}(S^2)`.
  It is only printed for comparison, it is not used in the Frenkel Hamiltonian.
  Requires :kword:`P1EX` and only has an effect in the :program:`RASSI` section with :kword:`EXCItonics`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="SAPT" APPEAR="Exciton SAPT exchange terms" KIND="SINGLE" REQUIRE="P1EX" LEVEL="ADVANCED">
              %%Keyword: SAPT <advanced>
              <HELP>
              Prints the first-order SAPT exchange energy in the S^2 approximation for each coupling (not used in the couplings).
              Requires P1EX.
              </HELP>
              </KEYWORD>

:kword:`S4OVerlap`
  Computes, for each coupling element, the fourth-order term :math:`S^4` of the intermolecular overlap and prints it next to
  the second-order term :math:`S^2`. :math:`S^4` is only printed for comparison, it is not used in the Frenkel Hamiltonian.
  The cost grows with the fourth power of the number of occupied orbitals of each monomer.
  Requires :kword:`P1EX` and only has an effect in the :program:`RASSI` section with :kword:`EXCItonics`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="S4OVERLAP" APPEAR="Exciton S4 overlap term" KIND="SINGLE" REQUIRE="P1EX" LEVEL="ADVANCED">
              %%Keyword: S4OV <advanced>
              <HELP>
              Computes the fourth-order overlap term S4 of each coupling and prints it next to S2 (not used in the couplings).
              Requires P1EX.
              </HELP>
              </KEYWORD>

:kword:`EXAList`
  Number of states of monomer A in the Frenkel exciton calculation, followed by the list of these states in the next line.
  The Frenkel Hamiltonian is set up for all products of the states in :kword:`EXAList` and :kword:`EXBList`, and the product of the two ground states.
  Both keywords must be given together, in the second of the two :program:`RASSI` sections.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="EXALIST" APPEAR="States of monomer A in Frenkel exciton calculation" KIND="INTS_COMPUTED" SIZE="1" REQUIRE="EXBLIST" LEVEL="BASIC">
              %%Keyword: EXAL <basic>
              <HELP>
              Number of states of monomer A, followed by the list of these states in the next line.
              </HELP>
              </KEYWORD>

:kword:`EXBList`
  Number of states of monomer B in the Frenkel exciton calculation, followed by the list of these states in the next line.
  See :kword:`EXAList`.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="EXBLIST" APPEAR="States of monomer B in Frenkel exciton calculation" KIND="INTS_COMPUTED" SIZE="1" REQUIRE="EXALIST" LEVEL="BASIC">
              %%Keyword: EXBL <basic>
              <HELP>
              Number of states of monomer B, followed by the list of these states in the next line.
              </HELP>
              </KEYWORD>

:kword:`RIXS`
  Selects the product states of a Frenkel exciton calculation by the number of valence states. Followed by two integers: the number of valence states
  of each monomer (including the ground state) and the number of core-excited states. The second number is read but currently not used.
  Besides the product of the two ground states, only those products are kept in which exactly one monomer is in a state above the valence states.
  The default is one valence state, i.e. all products with one excited monomer. The keyword is ignored if :kword:`EXAList` and :kword:`EXBList` are given.

  .. xmldoc:: <KEYWORD MODULE="RASSI" NAME="RIXS" APPEAR="Valence and core states in Frenkel exciton calculation" KIND="INTS" SIZE="2" LEVEL="ADVANCED">
              %%Keyword: RIXS <advanced>
              <HELP>
              Number of valence states (including the ground state) and number of core-excited states of each monomer in a Frenkel exciton calculation.
              </HELP>
              </KEYWORD>


Input example
.............

::

  >>COPY  "Jobiph file 1" JOB001
  >>COPY  "Jobiph file 2" JOB002
  >>COPY  "Jobiph file 3" JOB003

  &RASSI
  NR OF JOBIPHS= 3 4 2 2    --- 3 JOBIPHs. Nr of states from each.
  1 2 3 4; 3 4; 3 4         --- Which roots from each JOBIPH.
  CIPR; THRS= 0.02
  Properties= 4; 'MltPl  1'  1   'MltPl  1'  3    'Velocity'  1 'Velocity'  3
  * This input will compute eigenstates in the space
  * spanned by the 8 input functions. Assume only the first
  * 4 are of interest, and we want natural orbitals out
  NATO= 4

An NTO input example using the JobIph file from a state-averaged calculation is as follows: ::

  >>COPY  "Jobiph file 1" JOB001
  >>COPY  "Jobiph file 2" JOB002

  &RASSI
  NTOC
  Nr of JobIphs=2 1 1
  1; 2
  *This NTO calculation is performed for the ground state and the first
  *excited state of the previous calculation done in the &RASSCF module.

An SO-NTO input example from three singlets and two triplets: ::

  >>COPY  $Project.JobIph.s0s1s2 JOB001
  >>COPY  $Project.JobIph.t1t2 JOB002

  &RASSI
  Nr of JobIphs
  2 3 2
  1 2 3
  1 2
  SPINorbit
  ARGU *This minimizes the imaginary component of SO-NTOs
  SONT
  3
  1 2
  1 3
  2 3
  *Three pairs of SO-NTOs are requested, between SO state 1 and 2,
  *SO state 1 and 3, and SO state 2 and 3.
  *Note that the states are SO coupled states.

An illustrative hyperfine calculation input for :math:`\ce{HgF}` (:math:`\ce{^{199}Hg}`, :math:`\ce{^{19}F}`): ::

  >>COPY "Jobiph file 1" JOB001

  &RASSI
  Nr of JobIphs
  1 4
  1 2 3 4
  SPIN
  HFCAt
  2
  1 2
  NMASs
  199 19

The above input will be equivalent if users want to use :kword:`NSPIn` and or simplified::

  >>COPY "Jobiph file 1" JOB001

  &RASSI
  Nr of JobIphs
  1 4
  1 2 3 4
  SPIN
  HFCAt
  all
  NSPIn
  0.5 0.5

Because symmetry breaking may lift degeneracy, users can enforce degeneracy by setting :kword:`NCOU`.
For example, consider a quick calculation for the :math:`\ce{Er}` atom (pseudospin = 6; the ground state has 13-fold degeneracy)::

  &RASSI
  NrofJobIphs
  1 11
  1 2 3 4 5 6 7 8 9 10 11
  SPIN
  HFCAt
  all
  NCOU
  13

A minimal input for pNMR by using :kword:`NMRAt` and :kword:`NMRTemp`::

  &RASSI &END
  omega
  NrofJobIphs
    1 4
    1 2 3 4
  SPIN
  NMRAt
  3
  13 14 15
  NMRT
    100.0 300.0 10

.. index::
   pair: Frenkel exciton; RASSI

.. _UG\:sec\:rassi_exciton:

Frenkel exciton calculations
............................

:program:`RASSI` can set up and diagonalize a Frenkel exciton Hamiltonian for a dimer of two molecules A and B. The basis consists of products
:math:`\ket{I}=\ket{A_iB_k}` of the spin-free states of the two monomers, which are calculated separately. By default, the product of the two
ground states (state 1 of each monomer) and all products with one excited monomer are used; other selections are possible with :kword:`EXAList` and :kword:`EXBList`.

With :math:`E_I` the sum of the monomer energies, :math:`V_{IJ}` the Coulomb interaction of the electrons and nuclei of A with those of B,
:math:`K_{IJ}` the exchange integral contribution, and :math:`X_{IJ}` the sum of all terms with a single electron exchange (including :math:`K_{IJ}`),
the Hamiltonian is

* without further keywords: :math:`H_{IJ} = \delta_{IJ} E_I + V_{IJ}`

* with :kword:`KCOUl`: :math:`H_{IJ} = \delta_{IJ} E_I + V_{IJ} + K_{IJ}`

* with :kword:`P1EX`: :math:`H_{IJ} = \delta_{IJ} E_I + V_{IJ} + X_{IJ} - (P_{II}+P_{JJ}) V_{IJ} - \left[\boldsymbol{\Sigma}(\boldsymbol{V}+\boldsymbol{K}) + (\boldsymbol{V}+\boldsymbol{K})\boldsymbol{\Sigma}\right]_{IJ}`

In the last expression :math:`P_{IJ}` are the matrix elements of the operator that exchanges one electron between A and B. The term with
:math:`P_{II}+P_{JJ}` normalizes the product states, and the last term, with :math:`\Sigma_{IJ}=P_{IJ}` for :math:`I \neq J` and :math:`\Sigma_{II}=0`,
results from the Löwdin orthogonalization up to second order in the intermolecular overlap.
The energies are printed relative to the diagonal element of the product of the two ground states.

A calculation consists of the following steps:

#. Dimer calculation (:program:`GATEWAY` and :program:`SEWARD`) with one monomer as ghost and with :kword:`RICD`. The two geometries are given as two
   separate :kword:`COORD` entries, A first, and the ghost monomer is selected with :kword:`BSSE`. The runfile is copied to :file:`AUXRFIL1`.

#. :program:`GATEWAY`, :program:`SEWARD`, :program:`RASSCF` and :program:`RASSI` for the monomer that was the ghost in step 1, with :kword:`MONA` or :kword:`MONB`.

#. Dimer calculation with the other monomer as ghost and with ``fake ricd`` in :program:`SEWARD`, so that the Cholesky vectors of step 1 are kept.
   The runfile is copied to :file:`AUXRFIL2`.

#. The same as step 2 for the other monomer, with :kword:`EXCItonics` in the :program:`RASSI` input. This last :program:`RASSI` calculation can be repeated with
   other options (e.g. :kword:`SIZE`).

Either monomer can be calculated first. The following rules apply:

* ``BSSE=1`` (A is the ghost) belongs to :kword:`MONA`, and ``BSSE=2`` (B is the ghost) to :kword:`MONB`.

* The dimer calculations are done without symmetry (``Group=Nosym``) and with :kword:`NOMOve`.

* For :kword:`P1EX` and :kword:`KCOUl`, the keyword :kword:`EXOE` must be given in :program:`SEWARD` for the dimer.

* The atoms of each monomer must be in the same order, and have the same coordinates up to a common translation, in the monomer and in the dimer calculations.
  A rotation is not allowed.

* The monomers can be calculated with symmetry, using spherical basis functions. The atom order in all geometries must then be the one used by
  :program:`SEWARD` in the monomer calculation with symmetry, as printed in its list of Cartesian coordinates.

* The states of a monomer can come from several :file:`JOBIPH` files, e.g. for states of different symmetry. The first state of the first file must be the
  ground state. The orbitals of these files can be different; :kword:`P1EX` and :kword:`KCOUl` then need more time and memory.

* For :kword:`P1EX` and :kword:`KCOUl`, the two monomers must be calculated either both with or both without symmetry.

* No Frenkel Hamiltonian is built if spin--orbit coupling is requested in the same :program:`RASSI` calculation.

* The implementation is not parallelized, the calculations must be run with a single process.

:program:`RASSI` stops if the ghost monomer, the atom order or the coordinates do not fit.

An example for a dimer with the geometries in the files :file:`A.xyz` and :file:`B.xyz`, with three singlet states for each monomer: ::

  * Dimer basis, A is the ghost
  &GATEWAY
    Coord= A.xyz
    Coord= B.xyz
    BSSE= 1
    Basis= 6-31G
    NoMove
    Group= Nosym
    RICD
  &SEWARD
    EXOE
  >>COPY $Project.RunFile AUXRFIL1

  * Monomer A
  &GATEWAY
    Coord= A.xyz
    Basis= 6-31G
    NoMove
    Group= Nosym
  &SEWARD
  &RASSCF
    Spin= 1
    Inactive= 7
    NActEl= 10 0 0
    Ras2= 8
    CIRoot= 3 3 1
  &RASSI
    EJob
    Nr of JobIphs= 1 all
    MONA
    P1EX

  * Dimer basis, B is the ghost
  &GATEWAY
    Coord= A.xyz
    Coord= B.xyz
    BSSE= 2
    Basis= 6-31G
    NoMove
    Group= Nosym
  &SEWARD
    Fake RICD
    EXOE
  >>COPY $Project.RunFile AUXRFIL2

  * Monomer B and Frenkel Hamiltonian
  &GATEWAY
    Coord= B.xyz
    Basis= 6-31G
    NoMove
    Group= Nosym
  &SEWARD
  &RASSCF
    Spin= 1
    Inactive= 7
    NActEl= 10 0 0
    Ras2= 8
    CIRoot= 3 3 1
  &RASSI
    EJob
    Nr of JobIphs= 1 all
    MONB
    P1EX
    EXCItonics

.. xmldoc:: <KEYWORD MODULE="RASSI" NAME="SODIAG" KIND="INTS_COMPUTED" SIZE="1" LEVEL="UNDOCUMENTED" />

.. xmldoc:: <KEYWORD MODULE="RASSI" NAME="FILE" KIND="STRINGS_COMPUTED" SIZE="1" LEVEL="UNDOCUMENTED" />

.. xmldoc:: </MODULE>
