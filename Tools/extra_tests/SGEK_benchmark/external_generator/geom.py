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

"""Geometry builders for the external CASSCF benchmark (Angstrom)."""
import math

def lin(*pairs):
    """linear molecule along z: pairs (el, z)"""
    return [(e, 0.0, 0.0, z) for e, z in pairs]

def diat(a, b, r):
    if a == b:
        return lin((a, r / 2), (b, -r / 2))
    return lin((a, 0.0), (b, r))

def tri_yz(c, h, r, ang, r2=None):
    """C2v X-Y2 in yz plane, central atom c at origin, Y atoms at -z"""
    r2 = r if r2 is None else r2
    t = math.radians(ang / 2)
    return [(c, 0.0, 0.0, 0.0), (h, 0.0, r * math.sin(t), -r * math.cos(t)),
            (h, 0.0, -r2 * math.sin(t), -r2 * math.cos(t))]

def tri_xy(c, h, r1, r2, ang):
    """Cs X-Y2 in xy plane (generator Z), unequal bonds"""
    t = math.radians(ang)
    return [(c, 0.0, 0.0, 0.0), (h, r1, 0.0, 0.0), (h, r2 * math.cos(t), r2 * math.sin(t), 0.0)]

def pyramid(c, h, rs, hxh):
    """XH3 with C3 axis along z, H1 in xz plane (Cs generator Y); rs = (r1,r2,r3) with r2=r3"""
    # angle alpha between bond and -z from HXH: cos(hxh) = 1 - 1.5 sin^2(alpha)
    sa = math.sqrt((1 - math.cos(math.radians(hxh))) / 1.5)
    ca = math.sqrt(1 - sa * sa)
    out = [(c, 0.0, 0.0, 0.0)]
    for k, r in enumerate(rs):
        phi = math.radians(120 * k)
        out.append((h, r * sa * math.cos(phi), r * sa * math.sin(phi), -r * ca))
    return out

def methane(r):
    a = r / math.sqrt(3)
    return [('C', 0, 0, 0), ('H', a, a, a), ('H', -a, -a, a), ('H', a, -a, -a), ('H', -a, a, -a)]

def methane_c3v(r, r1):
    """CH4 with H1 along +z stretched to r1, others tetrahedral; Cs (generator Y)"""
    t = math.radians(109.4712)
    out = [('C', 0, 0, 0), ('H', 0, 0, r1)]
    for k in range(3):
        phi = math.radians(120 * k)
        out.append(('H', r * math.sin(t) * math.cos(phi), r * math.sin(t) * math.sin(phi), r * math.cos(t)))
    return out

def ethane(rcc, rch=1.094, hcc=111.2):
    """staggered ethane, C-C along x; C2h with C2 along z, sigma = xy plane"""
    out = [('C', rcc / 2, 0, 0), ('C', -rcc / 2, 0, 0)]
    t = math.radians(hcc)
    xh, R = rch * -math.cos(t), rch * math.sin(t)
    for phi in (0, 120, -120):
        p = math.radians(phi)
        out.append(('H', rcc / 2 + xh, R * math.cos(p), R * math.sin(p)))
    for phi in (180, 60, -60):
        p = math.radians(phi)
        out.append(('H', -rcc / 2 - xh, R * math.cos(p), R * math.sin(p)))
    return out

def ethylene_twist(rcc=1.339, rch=1.086, hch=117.6, twist=0.0):
    """C-C along z; top H at azimuth twist/2 (+180), bottom at -twist/2 (+180); D2 via XY YZ"""
    t = math.radians(hch / 2)
    R, dz = rch * math.sin(t), rch * math.cos(t)
    out = [('C', 0, 0, rcc / 2), ('C', 0, 0, -rcc / 2)]
    for s, az in ((1, twist / 2), (-1, -twist / 2)):
        for add in (0, 180):
            p = math.radians(az + add + 90)
            out.append(('H', R * math.cos(p), R * math.sin(p), s * (rcc / 2 + dz)))
    return out

def ethylene_planar(rcc=1.339, rch=1.086, hch=117.6):
    """planar ethylene in yz plane, C=C along z (D2h)"""
    return ethylene_twist(rcc, rch, hch, 0.0)

# ---------- planar 2D helpers (u,v) ----------
def _unit(v):
    n = math.hypot(*v)
    return (v[0] / n, v[1] / n)

def _rot(v, ang):
    a = math.radians(ang)
    return (v[0] * math.cos(a) - v[1] * math.sin(a), v[0] * math.sin(a) + v[1] * math.cos(a))

def add_h(pos, i, nbrs, d, el='H'):
    """one substituent along the outer bisector of atom i (2D)"""
    p = pos[i][1:]
    s = [0.0, 0.0]
    for j in nbrs:
        u = _unit((pos[j][1] - p[0], pos[j][2] - p[1]))
        s[0] += u[0]; s[1] += u[1]
    u = _unit((-s[0], -s[1]))
    return (el, p[0] + d * u[0], p[1] + d * u[1])

def add_h2(pos, i, j, d, ang=120.0, el='H'):
    """two substituents on terminal atom i bonded to j, at +-ang from the bond"""
    p = pos[i][1:]
    u = _unit((pos[j][1] - p[0], pos[j][2] - p[1]))
    out = []
    for a in (ang, -ang):
        w = _rot(u, a)
        out.append((el, p[0] + d * w[0], p[1] + d * w[1]))
    return out

def chain(els, bonds, angles, start_dir=0.0):
    """zigzag (all-trans) chain in 2D; angles = bond angles at internal atoms"""
    pos = [(els[0], 0.0, 0.0)]
    d = (math.cos(math.radians(start_dir)), math.sin(math.radians(start_dir)))
    turn = 1
    for k, b in enumerate(bonds):
        x, y = pos[-1][1:]
        pos.append((els[k + 1], x + b * d[0], y + b * d[1]))
        if k < len(angles):
            d = _rot(d, turn * (180 - angles[k]))
            turn = -turn
    return pos

def center2d(pos):
    cx = sum(p[1] for p in pos) / len(pos)
    cy = sum(p[2] for p in pos) / len(pos)
    return [(e, x - cx, y - cy) for e, x, y in pos]

def to_xy(pos2):
    return [(e, u, v, 0.0) for e, u, v in pos2]

def to_yz(pos2):
    return [(e, 0.0, u, v) for e, u, v in pos2]

def polyene(n, r_double=1.338, r_single=1.454, ang=123.6, rch=1.09):
    """all-trans C_nH_(n+2), n even, xy plane, inversion centre at origin (C2h: XY Z)"""
    bonds = [r_double if k % 2 == 0 else r_single for k in range(n - 1)]
    pos = chain(['C'] * n, bonds, [ang] * (n - 2))
    # centre on the middle bond
    m1, m2 = pos[n // 2 - 1], pos[n // 2]
    cx, cy = (m1[1] + m2[1]) / 2, (m1[2] + m2[2]) / 2
    pos = [(e, x - cx, y - cy) for e, x, y in pos]
    hs = add_h2(pos, 0, 1, rch) + add_h2(pos, n - 1, n - 2, rch)
    for i in range(1, n - 1):
        hs.append(add_h(pos, i, [i - 1, i + 1], rch))
    return symmetrize_inv(to_xy(pos + hs))

def symmetrize_inv(atoms):
    """average atom pairs related by inversion (removes round-off)"""
    out = list(atoms)
    used = set()
    for i, a in enumerate(atoms):
        if i in used:
            continue
        best = None
        for j, b in enumerate(atoms):
            if j in used or b[0] != a[0]:
                continue
            dd = (a[1] + b[1]) ** 2 + (a[2] + b[2]) ** 2 + (a[3] + b[3]) ** 2
            if best is None or dd < best[0]:
                best = (dd, j)
        j = best[1]
        b = atoms[j]
        x, y, z = (a[1] - b[1]) / 2, (a[2] - b[2]) / 2, (a[3] - b[3]) / 2
        out[i] = (a[0], x, y, z); out[j] = (a[0], -x, -y, -z)
        used.update((i, j))
    return out

def hexagon_yz(els, r, subs, axis_vertex=True):
    """6-ring in yz plane; vertex 0 on +z, going around; subs[k] = (el, d) or None"""
    pos = []
    for k in range(6):
        a = math.radians(60 * k)
        pos.append((els[k], r * math.sin(a), r * math.cos(a)))
    out = list(pos)
    for k in range(6):
        if subs[k]:
            el, d = subs[k]
            out.append(add_h(pos, k, [(k - 1) % 6, (k + 1) % 6], d, el))
    return to_yz(out)

def hexagon_xy(els, r, subs):
    pos = []
    for k in range(6):
        a = math.radians(60 * k)
        pos.append((els[k], r * math.sin(a), r * math.cos(a)))
    out = list(pos)
    for k in range(6):
        if subs[k]:
            el, d = subs[k]
            out.append(add_h(pos, k, [(k - 1) % 6, (k + 1) % 6], d, el))
    return to_xy(center2d(out)) if False else to_xy(out)

def ring5_yz(x, dxc, dcc1, angx, angc2, hx=None, h2=1.077, h3=1.078):
    """C2v five-ring X-C2=C3-C4=C5 in yz plane, X on +z axis; hx = X-H length or None"""
    a = math.radians(angx / 2)
    X = (x, 0.0, 0.0)
    C2 = ('C', dxc * math.sin(a), -dxc * math.cos(a))
    # direction C2->X, rotate by interior angle to get C2->C3 (turn away from axis)
    u = _unit((X[1] - C2[1], X[2] - C2[2]))
    w = _rot(u, angc2)
    if w[1] > 0:   # the ring continues downwards (away from X)
        w = _rot(u, -angc2)
    C3 = ('C', C2[1] + dcc1 * w[0], C2[2] + dcc1 * w[1])
    C4 = ('C', -C3[1], C3[2]); C5 = ('C', -C2[1], C2[2])
    pos = [X, C2, C3, C4, C5]
    out = list(pos)
    if hx:
        out.append(add_h(pos, 0, [1, 4], hx))
    out.append(add_h(pos, 1, [0, 2], h2)); out.append(add_h(pos, 4, [0, 3], h2))
    out.append(add_h(pos, 2, [1, 3], h3)); out.append(add_h(pos, 3, [2, 4], h3))
    # shift so the ring centre is near the origin along z
    zc = sum(p[2] for p in pos) / 5
    return to_yz([(e, u, v - zc) for e, u, v in out])

def fmt(atoms):
    return [f'  {e:<2s} {x:12.6f} {y:12.6f} {z:12.6f}' for e, x, y, z in atoms]
