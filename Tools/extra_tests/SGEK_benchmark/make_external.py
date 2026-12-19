#!/usr/bin/env python3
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

"""Regenerate the external cases ext001-ext100 (RI/extNNN.RI.input, Conventional/extNNN.Conv.input).
usage: MOLCAS=<OpenMolcas build with HDF5> python3 make_external.py <probe dir> <out dir>
The case definitions are in external_generator/ (cases.py: systems, geometries, active spaces; gen.py: input
templates and the choice of the active orbitals from closed-shell SCF probes in the target and minimal bases).
The probe SCF runs (serial, NoCD) go to <probe dir>; their orbitals decide orbital order and Alter, so a different
build or compiler can change the choice. The order ext001..ext100 is the 'design id' column of external.txt.
Needs numpy and h5py."""
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, 'external_generator'))
probe, out = (os.path.abspath(a) for a in sys.argv[1:3])
import gen
from cases import cases
gen.PROBE = probe
if not os.environ.get('MOLCAS'): sys.exit('set MOLCAS to an OpenMolcas build')
gen.MOLCAS = os.environ['MOLCAS']
names = [l.split('|')[-1].strip() for l in open(os.path.join(here, 'external.txt')) if not l.startswith('#')]
C = {c['name']: c for c in cases}
sel = [C[n] for n in names]
jobs = {}
for c in sel:
    for j in gen.plan(c):
        jobs[gen.probe_key(*j)] = j
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(4) as ex:
    for d, rc in ex.map(gen.run_probe, jobs.values()):
        if rc: sys.exit(f'probe failed: {d} rc={rc}')
for sub in ('RI', 'Conventional'): os.makedirs(os.path.join(out, sub), exist_ok=True)
for i, n in enumerate(names, 1):
    c = C[n]; d = gen.design(c)
    for kind, sub, ext in (('RICD', 'RI', 'RI'), ('NoCD', 'Conventional', 'Conv')):
        open(os.path.join(out, sub, f'ext{i:03d}.{ext}.input'), 'w').write(gen.make_input(c, d, i, kind))
print(f'{len(names)} cases written to {out}')
