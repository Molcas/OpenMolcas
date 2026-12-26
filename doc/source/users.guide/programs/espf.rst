.. index::
   single: Program; ESPF
   single: ESPF

.. _UG\:sec\:espf:

:program:`espf` (+ QM/MM interface)
===================================

.. only:: html

  .. contents::
     :local:
     :backlinks: none

.. _UG\:sec\:espf_description:

Description
-----------

.. xmldoc:: <MODULE NAME="ESPF">
            %%Description:
            <HELP>
            The ElectroStatic Potential Fitted (ESPF) method complements the
            one-electron hamiltonian with interaction between the QM charge 
            distribution and any external electrostatic potential or electric
            field. This module may be used for QM/MM computations. Use of 
            symmetry is forbidden.
            </HELP>

.. compound::

  The ElectroStatic Potential Fitted (ESPF) operators complements the one-electron Hamiltonian with electrostatic interactions between a multipolar multicenter representation of the quantum charge distribution and *any* external electrostatic potential or constant electric field. The approximate interaction energy is expressed as:

  .. math:: \Delta E^{\text{ESPF}} = \left ( Z_a - \sum_a \braopket {\Psi} {Q^a} {\Psi} \right ) V^a

  or as:

  .. math:: \Delta E^{\text{ESPF}} = -\mu \cdot F

  with :math:`Q^a` a multipole-like operator whose matrix elements are fitted to the electrostatic integrals due to electrons (determined on a grid surrounding the QM atoms), :math:`\mu` the total dipole moment of the system, :math:`V^a` the *external* electrostatic potential (and derivatives) at nucleus :math:`a`, :math:`F` the constant electric field. Energy and forces are available. A call to :program:`ESPF` right after :program:`SEWARD` is required to carry out such calculations.

*NOTE:* Always run :program:`SEWARD` + :program:`ESPF`. If not, very strange results may happen due to interactions counted twice or more!

*NOTE:* Symmetry is ignored since the external potential usually breaks the one given in :program:`GATEWAY`.

If no external potential is given, the :program:`ESPF` module can be used to compute atom-centered point charges and dipoles fitted to the electrostatic potential produced by the nuclei and electrons.

ESPF and QM/MM
--------------

The ESPF implementation has mainly been developed for hybrid quantum mechanics/molecular mechanics (QM/MM) computations, in which an extended molecular system is divided into two subsystems: the "active" center described by any QM method and its surroundings qualitatively treated with an empirical atomic forcefield. The current implementation can be used with a modified version of the :program:`TINKER` program.

Using |molcas| together with :program:`Tinker`
..............................................

|molcas| needs a modified version of :program:`TINKER`. The current patched version of :program:`TINKER`\ [#fn1]_ is **6.3.3**. There are two ways to obtain it:

* At configuration time, with the CMake option ``-DTINKER=ON`` (independent of ``-DTOOLS=ON``, which does not build :program:`TINKER`). :program:`TINKER` is then downloaded, patched and compiled together with |molcas|, and installed in :file:`$MOLCAS/tinker`; :command:`make install` checks that the installed |molcas| can run it. :program:`TINKER` does not depend on |molcas|, so a single patched :program:`TINKER` can be shared by several |molcas| installations. The following CMake variables can be used to adapt the build:

  ``TINKER_DIR``
    An existing patched :program:`TINKER` (the directory containing :file:`bin/tkr2qm_s`, e.g. :file:`$MOLCAS/tinker` of another installation). Nothing is downloaded or compiled, :file:`$MOLCAS/tinker` becomes a link to this directory.

  ``TINKER_SOURCE``
    Local :program:`TINKER` tarball (or a directory containing it) or URL to use instead of the default download location.
    If the automatic download fails, for example because :command:`curl` or :command:`wget` does not accept the certificate of the TINKER web site, download the tarball with a web browser and give its path here.

  ``TINKER_MAXATM``
    Maximum number of atoms in :program:`TINKER` (default 100000). A smaller value reduces the memory needed.

  ``TINKER_Fortran_COMPILER``
    Fortran compiler for :program:`TINKER`. Only GNU Fortran (or compatible) is supported. By default the |molcas| compiler is used if it is GNU Fortran, otherwise :command:`gfortran`.

  ``TINKER_MAKE_JOBS``, ``TINKER_MAKE_RETRIES``
    Number of parallel :command:`make` jobs and of compilation attempts.

* At any time, with the ":command:`molcas get_tinker`" command (the script is :file:`Tools/patch2tinker/get_tinker` in the sources). By default it installs :program:`TINKER` in :file:`$MOLCAS/tinker`, run :command:`molcas get_tinker -h` for the available options, e.g. ``-p DIR`` to install it somewhere else, ``-t FILE`` to use a tarball that was downloaded beforehand, or ``-y`` to run without asking for confirmation.

In both cases, the integrity of the downloaded tarball is verified with the SHA-256 checksum of its uncompressed contents, so that the tarball from the TINKER web site and differently compressed copies of it are all accepted.

.. [#fn1] https://dasher.wustl.edu/tinker/

The environment variable :variable:`TINKER` must point to the directory in which the :program:`TINKER` executable binaries are stored. If it is not set, :file:`$MOLCAS/tinker/bin` is used, which is where both methods above install it by default.

The most convenient way to define (i) the QM and MM subsystems and (ii) the subset of atoms known by |molcas| (all the QM ones and some MM ones, see below) can be achieved using the keyword :kword:`TINKER` in :program:`GATEWAY`. Accordingly, :program:`GATEWAY` will ask :program:`TINKER` to pass all information regarding the QM/MM partition.

Alternatively, the normal coordinate input in :program:`GATEWAY` can be used. For MM atoms that are to be known by |molcas|, if the atomic symbol is Xx, specify ``Xx...... / MM`` or ``Xx_MM`` in native or XYZ format, respectively. In this case you should make sure there is no mismatch between the |molcas| and :program:`TINKER` coordinates.

A final option is specifying :kword:`COORD`, with the atom labels to be used |molcas| and some dummy coordinates; and then :kword:`TINKER`, which will pick up the :program:`TINKER` coordinates, but keep the |molcas| labels. In order to use this combination, the :kword:`Expert` keyword must be specified before :kword:`TINKER` too.

The QM/MM method
................

.. compound::

  The Hamiltonian of the full QM/MM system is divided into three terms:

  .. math:: H=H_{\text{QM}}+H_{\text{MM}}+H_{\text{QM/MM}}

  The first one describes the QM part as it would be *in vacuo*, the second one describes the surroundings using a classical MM forcefield and the last one deals with the interactions between the QM and the MM subsystems. In its usual formulation, the last term is (for :math:`q` point charges interacting with :math:`N` nuclei and :math:`n` electrons):

  .. math:: H_{\text{QM/MM}}=\sum_{a=1}^{q}\sum_{b=1}^{N}\frac{Q_{a}Z_{b}}{R_{ab}}-
          \sum_{a=1}^{q}\sum_{i=1}^{n}\frac{Q_{a}}{r_{ai}}+\sum_{a=1}^{q}\sum_{b=1}^{N}E_{ab}^{\text{vdw}}+
          E^{\text{bonded}}

The first two terms deal with the electrostatic interactions between the QM charge distribution and the MM electrostatic potential. In |molcas| the ESPF method is used for this purpose.
A short-range van der Waals (vdW) term is added (vdW parameters are assigned to all the atoms --- both QM and MM). If the frontier between the two subsystems involves a bond, some bonded terms are used. For the sake of simplicity, the standard MM parameters are kept unchanged for the MM atoms but should be modified (or calculated) for the QM atoms (e.g. it may be necessary to fit the QM vdW parameters).

Most of MM forcefields use the "1--4 condition" to separate the bonded interactions (stretching, bending, torsion) from the non-bonded ones (electrostatic and vdW). Accordingly, non-bonded potentials are applied only if atoms are separated by 3 bonds or more. As for the QM/MM interactions, this procedure is kept with the exception that all the QM atoms experience the electrostatic potential generated by *all* the MM point charges (the QM/MM frontier case is considered later).

*NOTE:* Starting with |molcasviii|, all MM point charges interact with the QM charge distribution using the ESPF method (at variance with previous |molcas| versions in which the few MM atoms defined in :program:`GATEWAY` were interacting directly with the QM electrons and nuclei).

Link atoms
..........

When no bonds are involved between the QM and the MM parts, the QM/MM frontier definition is obvious and only the electrostatic and vdW interactions are taken into account. However, if one or several chemical bonds exist, the definition of a smooth and realistic frontier is needed. Several schemes, more or less sophisticated, have been proposed. In the current implementation, only the most basic one, the link atom (LA) scheme is included. For each QM/MM bond, the QM system includes a fictitious monovalent atom, hydrogen most of the time. The LA position can be constrained using the :kword:`LAMOROKUMA` keyword.

From the macromolecular point of view, link atoms do not exist, i.e. they should not interact with the MM part. However, this leads to severe overpolarization of the frontier, due to unbalanced interactions. Hence interactions between the link atoms and the MM electrostatic potential is kept. To remove problems that may arise from too strong interactions between a link atom and the closest MM point charges, these point charges may be spread in the MM neighborhood. For instance, in a protein, this procedure is mainly justified if the MM frontier atom is an :math:`\alpha` carbon (Amber- or Charmm-typed forcefields usually set these point charges close to zero).

Geometry optimization --- microiterations
.........................................

A |molcas| energy+gradient step is much more expensive than a :program:`TINKER` step. It is thus very convenient to use the microiteration technique, ensuring the MM subsystem geometry to be optimized at every |molcas| geometry. This can be requested in the :program:`TINKER` keyword file, using :kword:`QMMM-MICROITERATION ON`. As another trick to speed-up the geometry optimization convergence, an improved QM/MM Hessian can be built in :program:`SLAPAF` using the :kword:`RHIDDEN` keyword (note that adding the keyword :kword:`CARTESIAN` may help too).

.. TEMPORARILY REMOVED.
   The :program:`TINKER` package incorporates several polarizable forcefields, eg Amoeba, based on the induced dipoles approach. They can be selected for a QM/MM calculation. In that case, both the QM wavefunction and the MM induced dipoles are converged self-consistently during the SCF procedure, similarly to reaction-field calculations. In case of a State-Average CASSCF calculation, you must use the :kword:`RFRoot` keyword (see :program:`RASSCF`) to select the electronic state which is electrostatically coupled to the polarizable surroundings.

.. _UG\:sec\:espf_dependencies:

Dependencies
------------

The :program:`ESPF` program depends on :program:`SEWARD` for modifying the core Hamiltonian matrix and on :program:`ALASKA` for computing the extra contributions to the gradient.

.. index::
   pair: Files; ESPF

.. _UG\:sec\:espf_files:

Files
-----

:program:`ESPF` will use the following input
files: :file:`RYSRW`, :file:`ABDATA`, :file:`RUNFILE`, :file:`ONEINT` (for more information see :numref:`UG:sec:files_list`).
In addition, :program:`ESPF` uses :file:`ESPFINP` (the ESPF input file) and :file:`SEWARINP` (the Seward input file).

Please note that the external potential can be given within a file, separated from the :program:`ESPF` input file.

Intermediate files
..................

All the intermediate files are related to the use of :program:`ESPF` together :program:`TINKER`. The files allow for communication between the :program:`ESPF` program and the MM code. |molcas| uses one file to pass the QM atoms coordinates and ESPF-derived point charges to :program:`TINKER`. :program:`TINKER` uses the same file to pass the external potential, the MM-only energy and gradient components to |molcas|.

.. class:: filelist

:file:`TINKER.LOG`
  The log file of the Tinker run.

:file:`$Project.xyz`
  The coordinate file for :program:`TINKER`.

:file:`$Project.key`
  The keyword file for :program:`TINKER`.

:file:`$Project.qmmm`
  The communication file between |molcas| and :program:`TINKER`.

Output files
............

.. class:: filelist

:file:`ONEINT`
  One-electron integral file generated by the :program:`SEWARD` program.

:file:`RUNFILE`
  Communication file for subsequent programs.

:file:`ESPF.DATA`
  Ascii file containing some specific informations needed for subsequent calls to the :program:`ESPF` module.

.. _UG\:sec\:espf_input:

Input
-----

Below follows a description of the input to :program:`ESPF`.

In addition to the keywords and the comment lines, the input may contain blank lines. The input for each module is preceded by its name like: ::

  &ESPF

Compulsory keywords

.. class:: keywordlist

:kword:`EXTErnal`
  Specify how the external potential is provided. This keyword is compulsory in the first run of :program:`ESPF`. On the next line, one integer or a text string must be given:

  * One integer :math:`n` is given. If :math:`n` is 0, the next lines give the numbering, the values for the external potential, first and second derivatives for each atom. If :math:`n` is greater than 0, the :math:`n` next lines specify the sources of the external potential, each line gives three cartesian coordinates, one point charge, and (optionally) three dipole components. If Å is used as the length unit, the :kword:`ANGSTROM` keyword must be given right after :math:`n`.
  * The :kword:`NONE` word means that no external potential is given. Accordingly, the :program:`ESPF` module will compute the atomic point charges (and optionally dipoles) deriving from the electrostatic potential due to all electrons and nuclei.
  * The :kword:`TINKER` requests a QM/MM job using the |molcas|/:program:`TINKER` interface. Accordingly the external potential will be computed directly by :program:`TINKER`. Note that :program:`TINKER` requires at least two input files, ending with .xyz (coordinates/connectivity of the whole system) and .key (keywords). These files must share the name of the current |molcas| project. Optionally, you can add the :kword:`MULLIKEN` or :kword:`LOPROP` keyword after :kword:`TINKER`: it indicates what kind of charges are passed to :program:`TINKER`. These charges may be used during the MM microiterations. If no keyword is given, the ESPF multipoles are selected.
  * Any other word. The following characters up to the next space are taken as a file name and the rest of the line is ignored. Instead, the full input (including the first line) is read from the specified file and must follow the syntax specified above.

  .. xmldoc::  <KEYWORD MODULE="ESPF" NAME="EXTERNAL" APPEAR="External potential" INPUT="REQUIRED" KIND="CUSTOM" LEVEL="BASIC">
               <ALTERNATE KIND="CHOICE" LIST="NONE,TINKER" />
               <ALTERNATE KIND="STRING" />
               %%Keyword: External potential <basic>
               %%Tested ##371
               <HELP>
               Specify how the external potential is given. Can be given inline or in another file.
               </HELP>
               </KEYWORD>

:kword:`CEFld`
  Specify the 3 components of a constant electric field, in atomic units or in MV/cm if the 3 numbers are followed by :kword:`MV/CM`.

  .. xmldoc::  <KEYWORD MODULE="ESPF" NAME="CEFLD" APPEAR="Constant electric field" INPUT="REQUIRED" KIND="REALS" SIZE="3" LEVEL="BASIC">
               %%Keyword: Constant electric field <basic>
               %%Tested NONE
               <HELP>
               Specify a constant electric field (3 components, in au or MV/CM).
               </HELP>
               </KEYWORD>
 
Optional keywords

.. class:: keywordlist

:kword:`TITLE`
  Title of the job.

  .. xmldoc::  <KEYWORD MODULE="ESPF" NAME="TITLE" KIND="STRING" LEVEL="BASIC">
               %%Keyword: Title <basic>
               %%Tested: NONE
               <HELP>
               One line following this one is regarded as title.
               </HELP>
               </KEYWORD>

:kword:`MULTipoleOrder`
  Order of the ESPF multipolar operators. Allowed values are 0 (charges) or 1 (charges and dipoles). Default value is 0.

  .. xmldoc::  <KEYWORD MODULE="ESPF" NAME="MULT" APPEAR="Multipole order" KIND="INT" DEFAULT_VALUE="0" LEVEL="ADVANCED">
               %%Keyword: MultipoleOrder <basic>
               %%Tested ##371
               <HELP>
               Give the order of the ESPF operators. Only 0 (charges) or 1 (charges and dipoles).
               </HELP>
               </KEYWORD>

:kword:`GRID`
  Modify the grid specifications. The grid is made of points belonging to molecular surfaces defined according to the van der Waals radii of each quantum atom. Two schemes are available: LEBEDEV (the default) and PNT. On the next line, select the method with the LEBEDEV or PNT option.
  If PNT is selected, the same line must contain one integer (maximum number of shells around the van der Waals surface of the quantum atoms) and one real number (distance between the shells, in bohr unless the ANGSTROM option is given). All points within the van der Waals envelope are discarded to avoid the penetration effects. Note that the PNT grid is frozen in the gradient (no analytic grid derivatives).

  The LEBEDEV scheme (the default) builds an atom-centered grid made of Lebedev spheres, as in Huix-Rotllant and Ferré, *J. Chem. Theory Comput.* **17**, 538 (2021): each quantum atom carries a number of concentric spheres (given by the first integer on the line) of radius equal to the van der Waals radius of the atom plus an integer multiple of a radial spacing (the optional second real number on the line, in bohr unless the ANGSTROM option is given), and each sphere is discretized with a Lebedev angular grid (the optional second integer on the line gives the approximate number of angular points per sphere; the closest available Lebedev rule is used, 110 points by default). All grid points lying inside the van der Waals radius of any quantum atom are discarded, and all grid weights are set to 1. For instance, ``Grid = Lebedev 3 110 1.0 Angstrom`` selects 3 spheres per atom with 110 Lebedev points each and a radial spacing of 1 Å. Contrary to the PNT grid, the derivatives of the LEBEDEV grid points with respect to the nuclear coordinates are computed analytically and included in the energy gradient. Default values are 3 spheres per atom, 110 angular points per sphere, and a radial spacing of 1 Å.

  .. xmldoc::  <KEYWORD MODULE="ESPF" NAME="GRID" APPEAR="Grid spec." KIND="STRING" LEVEL="ADVANCED">
               %%Keyword: Grid <advanced>
               %%Tested ##371
               <HELP>
               Modify the grid specifications.
               </HELP>
               </KEYWORD>

:kword:`QCON`
  Enforce the exact conservation of the total molecular charge of the QM subsystem by using the charge-conserving ESPF atomic charge operator, *J. Chem. Theory Comput.* **17**, 538 (2021) (section II.C): the charge operator is modified as Q'_A = Q_A + (S - sum_B Q_B)/N_QM, which needs no extra pseudoinverse. The spurious charge due to the finite grid is shared equally between all the quantum atoms, both in the ESPF operator added to the one-electron Hamiltonian (through the average external potential on the QM atoms, Phi_av = sum_A phi_A / N_QM) and in its analytic energy derivatives, so that the total ESPF charge is exactly Z_tot - N_el at both the energy and gradient levels. Default is on; use the NOQCON keyword to switch it off.

  .. xmldoc::  <KEYWORD MODULE=\\\"ESPF\\\" NAME=\\\"QCON\\\" KIND=\\\"SINGLE\\\" LEVEL=\\\"ADVANCED\\\">\
               %%Keyword: QCON <advanced>
               %%Tested NONE
               <HELP>
               Enforce the exact conservation of the total QM charge (charge-conserving ESPF operator).
               </HELP>
               </KEYWORD>

:kword:`NOQCON`
  Switch off the total molecular charge enforcement (QCON), which is now the default. With NOQCON the plain ESPF operator is used and the total ESPF charge is not exactly conserved on the finite grid.

  .. xmldoc::  <KEYWORD MODULE=\\\"ESPF\\\" NAME=\\\"NOQCON\\\" KIND=\\\"SINGLE\\\" LEVEL=\\\"ADVANCED\\\">\
               %%Keyword: NOQCON <advanced>
               %%Tested NONE
               <HELP>
               Switch off the total QM charge conservation (charge-conserving ESPF operator).
               </HELP>
               </KEYWORD>

:kword:`SHOW`
  Requires the printing of the ESPF.DATA file.

  .. xmldoc::  <KEYWORD MODULE="ESPF" NAME="SHOW" KIND="SINGLE" LEVEL="ADVANCED">
               %%Keyword: Show <advanced>
               %%Tested NONE
               <HELP>
               Print the content of the ESPF.DATA file.
               </HELP>
               </KEYWORD>

:kword:`LAMOrokuma`
  Activate the Morokuma scheme for scaling the link atom positions in a QM/MM calculation. In the interface with :program:`TINKER`, the scaling factor is hard-coded (it is determined from the radii of the atoms involved in the QM/MM frontier bond).

  .. xmldoc::  <KEYWORD MODULE="ESPF" NAME="LAMO" KIND="SINGLE" LEVEL="ADVANCED">
               %%Keyword: LAMorokuma <advanced>
               %%Tested NONE
               <HELP>
               Set on the Morokuma's scheme for scaling the link atom positions.
               </HELP>
               </KEYWORD>

.. xmldoc:: </MODULE>

Examples
--------

ESPF example
............

This is a typical input for the calculation of the energy and the gradient of a glycine molecule feeling the pre-computed external potential due to 209 TIP3P water molecules.

.. extractfile:: ug/ESPF.input

  &Gateway
  Basis=STO-3G
  Coordi=16; Angstrom
  C  1.11820     0.72542    -2.75821
  C  1.20948     0.66728    -1.25125
  O  2.19794     1.10343    -0.67629
  H  2.02325     1.18861    -3.14886
  H  0.25129     1.31794    -3.04374
  H  1.02458    -0.28460    -3.15222
  N  0.17609     0.12714    -0.61129
  C  0.09389    -0.01123     0.84259
  C -1.21244    -0.67109     1.28727
  O -2.06502    -1.02710     0.48964
  H -0.61006    -0.21446    -1.14521
  H  0.92981    -0.61562     1.19497
  H  0.16338     0.97444     1.30285
  N -1.41884    -0.85884     2.57374
  H -0.73630    -0.57661     3.25250
  H -2.28943    -1.29548     2.82140

  &seward

  &espf
  MultipoleOrder = 0
  External = 0
  1  -0.048 -0.002 -0.006 -0.001  0.007 -0.009  0.002 -0.001  0.001 -0.001
  2  -0.047 -0.002  0.001 -0.002  0.003  0.000 -0.004  0.000 -0.001  0.000
  3  -0.053  0.004  0.000 -0.011  0.002  0.002 -0.004  0.002  0.003 -0.007
  4  -0.046  0.011 -0.009 -0.001  0.006 -0.005 -0.001  0.003  0.003 -0.004
  5  -0.042 -0.016 -0.011 -0.006  0.005 -0.007  0.003 -0.004 -0.001 -0.005
  6  -0.050  0.000  0.008  0.001  0.006 -0.006  0.000 -0.002  0.000 -0.001
  7  -0.039 -0.008  0.001  0.000  0.001 -0.002  0.001 -0.001 -0.001 -0.001
  8  -0.032 -0.007 -0.002  0.004  0.002 -0.003  0.001 -0.002  0.002 -0.001
  9  -0.011 -0.009  0.004  0.001  0.002  0.000 -0.002 -0.001  0.001  0.001
  10  0.000 -0.011  0.003  0.004  0.001  0.002 -0.003  0.001 -0.001  0.001
  11 -0.028 -0.008  0.004 -0.001 -0.001 -0.002  0.002 -0.001  0.001 -0.002
  12 -0.026  0.003 -0.008  0.014  0.002 -0.001 -0.001 -0.008  0.006 -0.009
  13 -0.037 -0.008 -0.003  0.004 -0.007  0.007  0.000  0.001  0.007 -0.001
  14 -0.016 -0.007  0.007 -0.008  0.003  0.003 -0.006  0.000  0.002  0.002
  15 -0.025  0.003  0.012 -0.007  0.003 -0.001 -0.002 -0.006  0.005  0.009
  16 -0.010 -0.011  0.000 -0.014  0.001  0.007 -0.008  0.001  0.000 -0.001

  &scf
  Charge = 0

  &alaska

|molcas|/:program:`Tinker` example
..................................

A typical input for a QM/MM calculation with the |molcas|/:program:`TINKER` interface. It is quite general since all the information related to the QM and MM subsystem definition is already included in the :program:`TINKER` key file.

.. extractfile:: ug/QMMM.input

  > EXPORT TINKER=$MOLCAS/tinker/bin_qmmm
  > COPY $PATH_TO/$Project.xyz $Project.xyz
  > COPY $PATH_TO/$Project.key $Project.key

   &Gateway
  Tinker
  Basis = STO-3G
  Group = Nosym

   &Seward

   &Espf
  External = Tinker
  LAMorok

This can be used, e.g. with the following :program:`TINKER` files. In this example, the asparate anion is cut into two pieces, the QM subsystem contains the end of the side-chain until the :math:`\beta` carbon atom. There is a link atom between the QM :math:`\beta` and MM :math:`\alpha` carbon atoms.

QMMM.xyz

.. extractfile:: ug/QMMM.xyz

  16  ASP
   1 N3    -0.040452    0.189961    0.173219   448     2     6    14    15
   2 CT    -0.011045   -0.060807    1.622395   449     1     3     7    11
   3 C      1.446535   -0.110535    2.028518   450     2     4     5
   4 O      1.902105    0.960982    2.409042   452     3
   5 O      2.137861   -0.898168    1.387158   452     3
   6 H      0.559257   -0.496270   -0.262338   451     1
   7 CT    -0.789906   -1.336520    1.982558   216     2     8    12    13
   8 C     -2.256402   -1.184505    1.571038   218     7     9    10
   9 O2    -2.460769   -0.949098    0.356151   219     8
  10 O2    -3.120135   -1.188969    2.465678   219     8
  11 H1    -0.478878    0.773493    2.145163   453     2
  12 HC    -0.356094   -2.194944    1.466324   217     7
  13 HC    -0.720511   -1.505463    3.058628   217     7
  14 H     -0.996208    0.061130   -0.151911   451     1
  15 H      0.304306    1.116522   -0.018698   451     1
  16 HLA   -0.283317   -0.506767    1.748300  2999     2     7

QMMM.key

.. extractfile:: ug/QMMM.key

  * Change $PATH_TO_TINKER
  parameters $PATH_TO_TINKER/params/amber99.prm
  QMMM 8
  QM -8 10 7 12 13
  MM 2
  LA 16
  * Add the atom type for the LA
  atom   2999    99    HLA     "Hydrogen Link Atom"        1      1.008     0
  charge -2  0.0
  charge -11 0.0
  QMMM-MICROITERATION ON
