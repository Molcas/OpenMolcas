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

"""Generate the external CASSCF benchmark inputs.
Used through ../make_external.py (probe SCF runs for the orbital choice, then the inputs). Stand-alone:
usage: gen.py probe   [names]   -> run SCF probes (NoCD) needed for the orbital choice
       gen.py write <outdir> [names] -> write RI/Conventional inputs (needs probes), print a summary
MOLCAS (environment) = an OpenMolcas build with HDF5; SGEK_EXT_PROBE (environment) = folder of the probe runs.
"""
import os, sys, re, json, subprocess, shutil, math
import numpy as np, h5py
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cases import cases
from geom import fmt

MOLCAS = os.environ.get('MOLCAS', '')
PROBE = os.environ.get('SGEK_EXT_PROBE', 'probe')
ZNUC = dict(H=1, He=2, Li=3, Be=4, B=5, C=6, N=7, O=8, F=9, Ne=10, Na=11, Mg=12, Al=13, Si=14, P=15, S=16, Cl=17,
            Ar=18, Sc=21, Ti=22, V=23, Cr=24, Mn=25, Fe=26, Co=27, Ni=28, Cu=29, Zn=30)
GNAME = {'X Y Z': 'D2h', 'X Y': 'C2v', 'XY Z': 'C2h', 'Z': 'Cs', 'Y': 'Cs', 'XY YZ': 'D2', '': 'C1'}

def ops(group):
    out = []
    for g in group.split():
        out.append(tuple(-1 if c in g else 1 for c in 'XYZ'))
    return out

def check_sym(atoms, group):
    for s in ops(group):
        for e, x, y, z in atoms:
            im = (s[0] * x, s[1] * y, s[2] * z)
            if not any(e2 == e and abs(im[0] - x2) + abs(im[1] - y2) + abs(im[2] - z2) < 1e-4
                       for e2, x2, y2, z2 in atoms):
                return False
    return True

def nelec(c):
    return sum(ZNUC[a[0]] for a in c['atoms']) - c['charge']

def scf_charge(c):
    if c['scfq'] is not None:
        return c['scfq']
    if nelec(c) % 2 == 0:
        return c['charge']
    return c['charge'] - 1 if c['charge'] > 0 else c['charge'] + 1

def gateway(c, basis, group, kind, title=None):
    L = ['&GATEWAY', '  Coord', f'  {len(c["atoms"])}', f'  {title or c["system"]}'] + fmt(c['atoms'])
    L += [f'  Basis = {basis}', f'  Group = {group if group else "NoSym"}', '  ' + kind]
    return L

def probe_key(c, basis, group):
    return f'{c["name"]}__{GNAME[group]}{"" if group in ("Z", "Y") else ""}_{group.replace(" ", "")}_{basis}'

def run_probe(args):
    """SCF probe (NoCD) in PROBE/<key>. A stored probe is reused only if its p.input is byte-identical to the one
    generated now (a changed geometry, basis or charge reruns it); the WorkDir inside the probe folder is always
    removed, also after a timeout or an error."""
    c, basis, group = args
    d = os.path.join(PROBE, probe_key(c, basis, group))
    L = gateway(c, basis, group, 'NoCD') + ['&SEWARD', '&SCF', f'  Charge = {scf_charge(c)}',
                                            '>> COPY $Project.ScfOrb $CurrDir/p.ScfOrb',
                                            '>> COPY $Project.scf.h5 $CurrDir/p.scf.h5']
    text = '\n'.join(L) + '\n'
    inp, orb = os.path.join(d, 'p.input'), os.path.join(d, 'p.scf.h5')
    if os.path.exists(orb) and os.path.exists(inp) and open(inp).read() == text:
        return d, 0
    for f in ('p.ScfOrb', 'p.scf.h5', 'p.log'):
        if os.path.exists(os.path.join(d, f)):
            os.remove(os.path.join(d, f))
    wd = os.path.join(d, 'wd')
    os.makedirs(wd, exist_ok=True)
    open(inp, 'w').write(text)
    env = dict(os.environ, MOLCAS=MOLCAS, OMP_NUM_THREADS='1', MOLCAS_WORKDIR=wd)
    try:
        with open(os.path.join(d, 'p.log'), 'w') as f:
            rc = subprocess.run([MOLCAS + '/pymolcas', 'p.input', '-b', '1'], cwd=d, env=env, stdout=f,
                                stderr=subprocess.STDOUT, timeout=900).returncode
    except subprocess.TimeoutExpired:
        rc = 124
    finally:
        shutil.rmtree(wd, ignore_errors=True)
    if rc and os.path.exists(orb):
        os.remove(orb)
    return d, rc

def read_inporb(fn):
    L = open(fn).read().split('\n')
    i = L.index('#INFO')
    nsym = int(L[i + 2].split()[1])
    nbas = [int(x) for x in L[i + 3].split()]
    norb = [int(x) for x in L[i + 4].split()]
    def block(tag):
        k = L.index(tag) + 1
        vals = []
        while not L[k].startswith('#'):
            if not L[k].startswith('*'):
                vals += [float(x) for x in L[k].split()]
            k += 1
        out, p = [], 0
        for n in norb:
            out.append(vals[p:p + n]); p += n
        return out
    occ, ene = block('#OCC'), block('#ONE')
    return nsym, nbas, norb, occ, ene

ROW = lambda z: 1 if z <= 2 else 2 if z <= 10 else 3 if z <= 18 else 4

def valence_flags(ids, labels, basis):
    """basis functions of the valence shells (no core, no correlating/polarization shells):
    H s1; Li-Ne s2 p1; Na-Ar s3 p2; Sc-Zn s4 d1; split-valence Pople bases: both valence shells"""
    split = basis.upper().startswith('6-31') or basis.upper().startswith('STO')
    out = []
    for c, n, l, m in ids:
        lab = re.match(r'[A-Za-z]+', labels[c - 1]).group(0)
        el = lab[:2].capitalize() if lab[:2].capitalize() in ZNUC else lab[0].upper()
        z = ZNUC[el]; r = ROW(z)
        vs = {1: (1,), 2: (2,), 3: (3,), 4: (4,)}[r]
        vp = {1: (), 2: (1,), 3: (2,), 4: ()}[r]
        vd = (1,) if r == 4 and z >= 21 else ()
        if split and r in (1, 2, 3):
            vs = (vs[0], vs[0] + 1); vp = (vp[0], vp[0] + 1) if vp else ()
        if basis.upper().startswith('STO'):
            vs = {1: (1,), 2: (2,), 3: (3,)}[r]; vp = {1: (), 2: (1,), 3: (2,)}[r]
        ok = (l == 0 and n in vs) or (l == 1 and n in vp) or (l == 2 and n in vd)
        out.append(ok)
    return np.array(out)

def valence_scores(h5, basis):
    f = h5py.File(h5, 'r')
    nb = [int(x) for x in f.attrs['NBAS']]
    labels = [x.decode().strip() for x in f['CENTER_LABELS'][:]]
    ids = f['BASIS_FUNCTION_IDS'][:]
    C = f['MO_VECTORS'][:]; S = f['AO_OVERLAP_MATRIX'][:]
    out, p, q = [], 0, 0
    for n in nb:
        Ck = np.reshape(C[q:q + n * n], (n, n)); Sk = np.reshape(S[q:q + n * n], (n, n))
        v = valence_flags(ids[p:p + n], labels, basis)
        out.append([float((Ck[i] * (Sk @ Ck[i]))[v].sum()) for i in range(n)])
        p += n; q += n * n
    return out

def select(c, P):
    """categories per irrep for the selection probe P: list of lists of 'I','A','S'"""
    nsym, nbas, norb, occ, ene = P[:5]
    cat = [['I' if o > 1.5 else ('S' if o < 0.5 else '?') for o in occ[k]] for k in range(nsym)]
    if any('?' in x for x in cat):
        raise ValueError('fractional SCF occupation')
    allirr = tuple(range(1, nsym + 1))
    if isinstance(c['occ'], dict):
        for k in range(nsym):
            n = c['occ']['core'].get(k + 1, 0)
            occk = [j for j in range(norb[k]) if cat[k][j] == 'I']
            occk.sort(key=lambda j: ene[k][j])
            for j in occk[n:]:
                cat[k][j] = 'A'
    else:
        for irr, n in c['occ']:
            cand = [(ene[k - 1][j], k - 1, j) for k in (irr or allirr) for j in range(norb[k - 1])
                    if cat[k - 1][j] == 'I']
            cand.sort(reverse=True)
            if len(cand) < n:
                raise ValueError(f'not enough occupied in {irr}')
            for _, k, j in cand[:n]:
                cat[k][j] = 'A'
    if c['vir'] == 'all':
        for k in range(nsym):
            cat[k] = ['A' if x == 'S' else x for x in cat[k]]
    else:
        for irr, n in c['vir']:
            cand = [(ene[k - 1][j], k - 1, j) for k in (irr or allirr) for j in range(norb[k - 1])
                    if cat[k - 1][j] == 'S']
            sc = P[5]
            if c['basis'].upper().startswith(('6-31', 'STO')):
                # split-valence/minimal: the score cannot tell valence from diffuse shells; keep energy order
                sc = [[0.0] * len(x) for x in sc]
            # rank by valence character (canonical virtuals in big bases are often diffuse), energy breaks ties
            cand = [(-round(sc[k][j], 2), e, k, j) for e, k, j in cand]
            cand.sort()
            cand = [(e, k, j) for _, e, k, j in cand]
            if len(cand) < n:
                raise ValueError(f'not enough virtuals in {irr}')
            for _, k, j in cand[:n]:
                cat[k][j] = 'A'
    return cat

def map_cats(Psel, cat, Prun):
    """map categories from the selection probe onto the run probe by orbital energies"""
    a = sorted((e, cat[k][j], o) for k in range(Psel[0]) for j, (e, o) in enumerate(zip(Psel[4][k], Psel[3][k])))
    b = sorted((e, k, j, o) for k in range(Prun[0]) for j, (e, o) in enumerate(zip(Prun[4][k], Prun[3][k])))
    if len(a) != len(b):
        raise ValueError('orbital count mismatch')
    rcat = [[None] * Prun[2][k] for k in range(Prun[0])]
    maxd = 0.0
    for i, ((ea, ca, oa), (eb, k, j, ob)) in enumerate(zip(a, b)):
        maxd = max(maxd, abs(ea - eb))
        if abs(oa - ob) > 0.5:
            raise ValueError('occupation mismatch in mapping')
        rcat[k][j] = ca
    if maxd > 1e-4:
        raise ValueError(f'energy mismatch {maxd:.2e}')
    # degenerate groups must not mix categories
    for i in range(1, len(a)):
        if abs(a[i][0] - a[i - 1][0]) < 1e-6 and a[i][1] != a[i - 1][1]:
            raise ValueError('degenerate orbitals split between categories')
    return rcat, maxd

def layout(rcat):
    """Inactive, Ras2 per irrep and the Alter pairs that order each irrep as I..A..S"""
    inact, ras2, alter = [], [], []
    for k, cats in enumerate(rcat):
        want = sorted(cats, key=lambda x: 'IAS'.index(x))
        cur = list(cats)
        for p in range(len(cur)):
            if cur[p] != want[p]:
                q = next(q for q in range(p + 1, len(cur)) if cur[q] == want[p])
                cur[p], cur[q] = cur[q], cur[p]
                alter.append((k + 1, p + 1, q + 1))
        inact.append(cats.count('I')); ras2.append(cats.count('A'))
    return inact, ras2, alter

def mb_basis(c):
    b = c['basis'].upper()
    if b.startswith('ANO-RCC'):
        return 'ANO-RCC-MB'
    if b.startswith('ANO-S'):
        return 'ANO-S-MB'
    if b.startswith('ANO-L'):   # no ANO-L-MB alias: minimal contraction of ANO-L per element
        els = sorted({a[0] for a in c['atoms']})
        return ', '.join(f'{e}.ANO-L...{"1s" if e == "H" else "2s1p"}.' for e in els)
    raise ValueError('template A needs an ANO target basis')

def plan(c):
    sbasis = mb_basis(c) if c['tmpl'] == 'A' else c['basis']
    sel = c['sel'] if c['sel'] is not None else c['group']
    jobs = [(c, sbasis, sel)]
    if sel != c['group']:
        jobs.append((c, sbasis, c['group']))
    return jobs

def design(c):
    jobs = plan(c)
    P = [read_inporb(os.path.join(PROBE, probe_key(*j), 'p.ScfOrb')) +
         (valence_scores(os.path.join(PROBE, probe_key(*j), 'p.scf.h5'), j[1]),) for j in jobs]
    cat = select(c, P[0])
    maxd = 0.0
    if len(P) > 1:
        rcat, maxd = map_cats(P[0], cat, P[1])
        Prun = P[1]
    else:
        rcat, Prun = cat, P[0]
    inact, ras2, alter = layout(rcat)
    nact_occ = sum(1 for k in range(Prun[0]) for j, x in enumerate(rcat[k]) if x == 'A' and Prun[3][k][j] > 1.5)
    nactel = 2 * nact_occ + (scf_charge(c) - c['charge'])
    ne = nelec(c)
    assert 2 * sum(inact) + nactel == ne, (c['name'], inact, nactel, ne)
    if (nactel % 2) == (c['spin'] % 2) or nactel > 2 * sum(ras2) or nactel < 0:
        raise ValueError(f'nactel {nactel} inconsistent with spin {c["spin"]} / ras2 {sum(ras2)}')
    occ_run = [sum(1 for o in Prun[3][k] if o > 1.5) for k in range(Prun[0])]
    return dict(rcat=rcat, inact=inact, ras2=ras2, alter=alter, nactel=nactel, nact=sum(ras2), scf_occ=occ_run,
                nbas_sel=sum(P[0][1]), maxd=maxd)

def rasscf(c, d, fileorb, alter):
    L = ['&RASSCF', f'  FileOrb = {fileorb}', f'  Spin = {c["spin"]}', f'  Symmetry = {c["sym"]}',
         f'  nActEl = {d["nactel"]} 0 0', '  Inactive = ' + ' '.join(map(str, d['inact'])),
         '  Ras2 = ' + ' '.join(map(str, d['ras2']))]
    n = c['roots']
    L.append(f'  CIRoot = {n} {n} 1')
    if alter:
        L.append(f'  Alter = {len(alter)}; ' + '; '.join(f'{k} {p} {q}' for k, p, q in alter))
    return L

def make_input(c, d, num, kind):
    tag = 'RI integrals: RICD' if kind == 'RICD' else 'conventional integrals: NoCD'
    G = GNAME[c['group']]
    roots = '' if c['roots'] == 1 else f', SA-{c["roots"]}'
    hdr = (f'* S-GEK benchmark external case ext{num:03d} ({tag}): {c["system"]}; {c["basis"]}; '
           f'CAS({d["nactel"]},{d["nact"]}){roots}; {G}; designed Dec 2026, not from the test suite')
    L = [hdr, f'* charge {c["charge"]}, spin multiplicity {c["spin"]}, state symmetry {c["sym"]} ({G}); geometry: {c["geo"]}',
         f'* why: {c["why"]}']
    occ = '  Occupied = ' + ' '.join(map(str, d['scf_occ']))
    if c['tmpl'] == 'A':
        mb = mb_basis(c)
        L += [f'* start: minimal-basis ({mb}) SCF + CASSCF (active space chosen there), EXPBAS to the target basis']
        L += gateway(c, mb, c['group'], kind) + ['&SEWARD', '&SCF', occ]
        L += rasscf(c, d, '$Project.ScfOrb', d['alter'])
        L += ['>> COPY $Project.RasOrb INPMB', '>> COPY $Project.RunFile RUNFIL1', '>> RM $Project.RunFile']
        L += gateway(c, c['basis'], c['group'], kind) + ['&SEWARD', '>> COPY $Project.RunFile RUNFIL2',
                                                         '>> COPY INPMB INPORB', '&EXPBAS']
        L += rasscf(c, d, '$Project.ExpOrb', [])
    else:
        L += ['* start: closed-shell SCF in the target basis, active orbitals chosen per irrep (Alter where needed)']
        L += gateway(c, c['basis'], c['group'], kind) + ['&SEWARD', '&SCF', occ]
        L += rasscf(c, d, '$Project.ScfOrb', d['alter'])
    return '\n'.join(L) + '\n'

def main():
    mode = sys.argv[1]
    if mode == 'probe':
        names = sys.argv[2:]
        sel = [c for c in cases if not names or c['name'] in names]
        for c in sel:
            if not check_sym(c['atoms'], c['group']) or (c['sel'] and not check_sym(c['atoms'], c['sel'])):
                print('SYMMETRY FAIL', c['name'])
        jobs = {}
        for c in sel:
            for j in plan(c):
                jobs[probe_key(*j)] = j
        with ThreadPoolExecutor(4) as ex:
            for d, rc in ex.map(run_probe, jobs.values()):
                if rc:
                    print('PROBE FAIL', d, rc)
    elif mode == 'write':
        out = sys.argv[2]
        names = sys.argv[3:]
        sel = [c for c in cases if not names or c['name'] in names]
        os.makedirs(os.path.join(out, 'RI'), exist_ok=True); os.makedirs(os.path.join(out, 'Conv'), exist_ok=True)
        res = {}
        for c in sel:
            try:
                d = design(c)
            except Exception as e:
                print(f'DESIGN FAIL {c["name"]}: {e}')
                continue
            res[c['name']] = d
            for kind, sub, ext in (('RICD', 'RI', 'RI'), ('NoCD', 'Conv', 'Conv')):
                open(os.path.join(out, sub, f'{c["name"]}.{ext}.input'), 'w').write(make_input(c, d, 0, kind))
            print(f'{c["name"]:20s} {c["tmpl"]} {GNAME[c["group"]]:4s} CAS({d["nactel"]},{d["nact"]}) '
                  f'inact={d["inact"]} ras2={d["ras2"]} alter={len(d["alter"])} maxd={d["maxd"]:.1e}')
        json.dump(res, open(os.path.join(out, 'design.json'), 'w'), indent=1)

if __name__ == '__main__':
    main()
