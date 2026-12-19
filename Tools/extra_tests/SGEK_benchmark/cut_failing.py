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

"""cut_failing.py <orig dir> <bench dir> <smoke dir> [--apply]
For every benchmark input whose smoke log ends with rc != 0: take the uncut input from <orig dir> (make_benchmark.py
output), find the failing input-level module run in the log (first Stop with an rc other than _RC_ALL_IS_WELL_ /
_RC_INVOKED_OTHER_MODULE_, or the last Start without a Stop; modules invoked by another module belong to the invoking
run), and cut the input just before that module's '&' line if (1) the k-th '&' line is that module, (2) no flow
control block (>>DO, >>IF, ...) before the cut point contains a module or is still open there, (3) a &RASSCF precedes it. The '>>FILE ... >>EOF' blocks after
the cut point are kept (appended). Otherwise the input is removed. Prints CUT/REMOVE; --apply writes into <bench dir>."""
import os, re, sys
O, B, S = sys.argv[1:4]; apply = '--apply' in sys.argv
OPEN = re.compile(r'^\s*>+\s*(do\w*|if|foreach|loop)\b', re.I)
CLOSE = re.compile(r'^\s*>+\s*(enddo|endif|end\s*do|end\s*if|endforeach|endloop)\b', re.I)
def flow_bad(L, i):  # a module line inside a flow-control block before line i, or a block open at line i
    d = 0
    for l in L[:i]:
        if OPEN.match(l): d += 1
        elif CLOSE.match(l): d -= 1
        elif MOD.match(l) and d: return True
    return d != 0
FILE0 = re.compile(r'^\s*>+\s*file\b', re.I); FILE1 = re.compile(r'^\s*>+\s*eof\b', re.I)
MOD = re.compile(r'^\s*&\s*([A-Za-z_0-9]+)')
EV = re.compile(r'--- (Start|Stop) Module: (\S+)(?: at .*?/rc=(\S+?) ---)?')
OK = ('_RC_ALL_IS_WELL_', '_RC_INVOKED_OTHER_MODULE_')
for log in sorted(os.listdir(S)):
    if not log.endswith('.log'): continue
    txt = open(os.path.join(S, log), errors='replace').read()
    m = re.search(r'^rc=(\d+)', txt, re.M)
    if not m or m.group(1) == '0': continue
    name = log[:-4] + '.input'
    rel = next(os.path.join(d, name) for d in ('RI', 'Conventional', 'problematic') if os.path.exists(os.path.join(O, d, name)))
    runs, invoker, fail, k = [], None, None, None; open_run = None
    for t, nm, rc in EV.findall(txt):
        nm = nm.lower()
        if t == 'Start':
            if invoker:
                if nm == invoker: invoker = None
                continue
            runs.append(nm); open_run = len(runs)
        else:
            if rc == '_RC_INVOKED_OTHER_MODULE_' and not invoker: invoker = nm; continue
            if invoker: continue
            open_run = None
            if rc not in OK and fail is None: fail, k = runs[-1], len(runs); break
    if fail is None and open_run: fail, k = runs[open_run - 1], open_run
    L = open(os.path.join(O, rel)).read().split('\n')
    mods = [(i, MOD.match(l).group(1).lower()) for i, l in enumerate(L) if MOD.match(l)]
    why = ''
    if fail is None: why = 'no failing module found'
    elif k > len(mods): why = 'more module runs than & lines'
    else:
        i, nm = mods[k - 1]
        if not nm.startswith(fail[:4]): why = f'module order mismatch ({nm} vs {fail})'
        elif flow_bad(L, i): why = 'module inside flow control before the cut point, or block open at it'
        elif not any(n == 'rasscf' for _, n in mods[:k - 1]): why = f'no RASSCF before the failing {fail}'
    if why:
        print(f'REMOVE {rel}  fail={fail}  ({why})')
        if apply and os.path.exists(os.path.join(B, rel)): os.remove(os.path.join(B, rel))
        continue
    i = mods[k - 1][0]; keep, inblk = [], False
    for l in L[i:]:
        if FILE0.match(l): inblk = True
        if inblk: keep.append(l)
        if inblk and FILE1.match(l): inblk = False
    print(f'CUT    {rel}  fail={fail} (run {k})  at line {i + 1} of {len(L)}, {len(keep)} FILE-block lines kept')
    if apply:
        hdr = L[0] + f'; cut before the failing &{fail.upper()} (module error in the smoke run)'
        open(os.path.join(B, rel), 'w').write('\n'.join([hdr] + L[1:i]).rstrip() + '\n' + ('\n' + '\n'.join(keep) + '\n' if keep else ''))
