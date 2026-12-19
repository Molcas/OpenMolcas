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

"""Make the S-GEK timing benchmark inputs: every RASSCF test of the suite twice, once with RI
(RICD) and once with conventional (NoCD) integrals. usage: make_benchmark.py <test dir> <list> <outdir> <problematic>
Per input: the checkfile block is dropped; in every &GATEWAY (else &SEWARD when there is no &GATEWAY) the integral
keywords are removed and RICD or NoCD is put in; in GATEWAY/SEWARD the integral-method options go too (Cholesky family, CDThreshold/ThrCholesky/Span + value line,
aCD/acCD basis, RIJ/RIJK/RIC, CHOInput ... EndC blocks); in the other modules the CHOInput blocks and LocK are kept
for RI and removed for conventional integrals; a header line marks the variant."""
import re, sys, os
KEYS1 = re.compile(r'^\s*(nocd|ricd|rij|rijk|ric|cholesky|low\s+cholesky|medium\s+cholesky|high\s+cholesky|accd(\s+basis)?|acd(\s+basis)?|lock)\s*$', re.I)
KEYV = re.compile(r'^\s*(cdthreshold|cdth\w*|thrcholesky|thrc\w*|span)\s*(=\s*\S+)?\s*$', re.I)
def convert(lines, kind):
    out, mod, skip_block, skip_next, have_gw = [], '', False, False, any(re.match(r'^\s*&gateway', l, re.I) for l in lines)
    removed = []
    for l in lines:
        if skip_next:
            skip_next = False; removed.append((mod, l.strip())); continue
        if skip_block:
            removed.append((mod, l.strip()))
            if re.match(r'^\s*endc', l, re.I): skip_block = False
            continue
        m = re.match(r'^\s*&(\w+)', l)
        if m:
            mod = m.group(1).upper(); out.append(l)
            if mod == 'GATEWAY' or (mod == 'SEWARD' and not have_gw):
                out.append('  ' + ('RICD' if kind == 'RI' else 'NoCD') + '\n')
            continue
        intmod = mod in ('GATEWAY', 'SEWARD')
        if re.match(r'^\s*choinput', l, re.I) and (intmod or kind != 'RI'):
            skip_block = True; removed.append((mod, l.strip())); continue
        if KEYS1.match(l) and (intmod or kind != 'RI'):
            removed.append((mod, l.strip())); continue
        mv = KEYV.match(l)
        if mv and intmod:
            removed.append((mod, l.strip()))
            if not mv.group(2): skip_next = True
            continue
        out.append(l)
    return out, removed
def main():
    tdir, lst, odir, prob = sys.argv[1:5]
    P = set(open(prob).read().split())
    tag = {'RI': 'RI', 'Conventional': 'Conv'}
    log = []
    for t in open(lst).read().split():
        src = os.path.join(tdir, t.split('_', 1)[0], t.split('_', 1)[1] + '.input')
        L = open(src).readlines()
        if any(l.startswith('>>FILE checkfile') for l in L):
            L = L[:[i for i, l in enumerate(L) if l.startswith('>>FILE checkfile')][0]]
        kinds = [('problematic', 'RI')] if t in P else [('RI', 'RI'), ('Conventional', 'Conventional')]
        for folder, kind in kinds:
            out, rem = convert(L, kind)
            hdr = f'* S-GEK benchmark ({kind} integrals: {"RICD" if kind == "RI" else "NoCD"}), from test/{t.replace("_", "/", 1)}.input; checkfile removed\n'
            os.makedirs(os.path.join(odir, folder), exist_ok=True)
            fn = os.path.join(odir, folder, f'{t}.{tag[kind]}.input')
            open(fn, 'w').writelines([hdr] + out)
            for mod, r in rem: log.append(f'{folder}\t{t}\t{mod}\t{r}')
    open(os.path.join(odir, 'removed_keywords.txt'), 'w').write('\n'.join(log) + '\n')
main()
