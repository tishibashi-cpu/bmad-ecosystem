#!/usr/bin/env python3
"""Compare synrad3d-generated photons with SAD PhotonList, per group of source elements.

usage: compare_photons.py synrad3d.dat rad_int.txt sad_photons_by_ele.dat sad_photons.dat PREFIX[,PREFIX...] [MARGIN[:PREFIX,...]]

  synrad3d.dat            synrad3d dat_file (photon_number_factor gives the photons per beam particle)
  rad_int.txt             output of fortran/rad_int_dump (element names and exit s, to find the source element)
  sad_photons_by_ele.dat  from sad/photons/photon_dump.sad (its header gives np0)
  sad_photons.dat         raw PhotonList from photon_dump.sad
  PREFIX,...              element name prefixes that define the groups; other elements go to "other"
  MARGIN[:PREFIX,...]     optional, in m. A synrad3d photon from an "other" element within MARGIN of a grouped
                          element goes to that group (only to the groups listed after ":", if given). Use about half the largest bend F1 when synrad3d is run with
                          sr3d_params%bend_fringe_radiation: the outer half of each edge ramp then radiates outside
                          the bend, while SAD keeps all fringe radiation inside the bend

Printed per group: photons and energy per beam particle per pass, the statistical error of the energy ratio
(+-, from the spread of photon energies: about 2/sqrt(n) for one bend, larger for a quadrupole whose field varies), mean photon energy, fraction above
1/5/10 keV, and the vertical angle: median, and median |y' - median| for photons above 1 keV.
The synrad3d angle is Vy in the local frame. SAD gives the direction in its global frame, where GZ is
vertical and points along -y, so -nz is used. In tilted frames (e.g. a detector solenoid frame) the medians
of the two then differ by the frame tilt.
"""
import sys, bisect, collections, re
import numpy as np

dat, radint, sad_ele, sad_raw, prefixes = sys.argv[1:6]
margin, mgroups = 0., None
if len(sys.argv) > 6:
    m = sys.argv[6].split(':')
    margin = float(m[0])
    if len(m) > 1: mgroups = [p.upper() for p in m[1].split(',') if p]
prefixes = [p.upper() for p in prefixes.split(',') if p]

def grp(name):
    b = re.split(r'[#\\.]', name)[0].upper()
    for p in prefixes:
        if b.startswith(p): return p
    return 'other'

names, s_end = [], []
for l in open(radint):
    if l.startswith('#'): continue
    x = l.split(); names.append(x[1]); s_end.append(float(x[2]))

fac = None
A = collections.defaultdict(list)
for l in open(dat):
    if l.startswith('# photon_number_factor'): fac = float(l.split('=')[1])
    if l.startswith('#') or not l.strip(): continue
    x = l.split()
    s0 = float(x[7])
    g = grp(names[bisect.bisect_left(s_end, s0)])
    if g == 'other' and margin > 0:
        for d in (margin, -margin):
            i = min(bisect.bisect_left(s_end, s0 + d), len(names) - 1)
            gi = grp(names[i])
            if gi != 'other' and (mgroups is None or gi in mgroups): g = gi; break
    A[g].append((float(x[2]), float(x[6])))

idx = {}; npart = None
for l in open(sad_ele):
    if l.startswith('# np'): npart = int(l.split()[2])
    if l.startswith('#'): continue
    x = l.split(); idx[int(x[0])] = x[1]
B = collections.defaultdict(list)
for l in open(sad_raw):
    if l.startswith('#'): continue
    x = l.split()
    B[grp(idx[int(x[11])])].append((float(x[0]), -float(x[6])))

def stats(v, w):
    if not v: return [0.] * 10
    a = np.array(v); E, y = a[:, 0], a[:, 1]
    m = np.median(y); hi = y[E > 1e3]
    spread = np.median(np.abs(hi - m)) if len(hi) else 0.
    # last entry: relative statistical error of the energy sum (compound Poisson: sqrt(sum E^2) / sum E)
    return [len(E) * w, E.sum() * w, E.mean(), (E > 1e3).mean(), (E > 5e3).mean(), (E > 1e4).mean(), m * 1e6, spread * 1e6, len(E),
            np.sqrt((E**2).sum()) / E.sum()]

keys = sorted(set(A) | set(B), key=lambda k: -len(B[k]))
print('Per beam particle per pass.  s = synrad3d (Bmad), S = SAD.  Angles in urad.')
print('%-9s %8s %8s %6s %9s %9s %6s %6s %7s %7s %6s %6s %7s %7s %6s %6s %8s %8s' % ('group', 'N_s', 'N_S', 's/S',
      'U_s eV', 'U_S eV', 's/S', '+-', '<E>_s', '<E>_S', '>1k_s', '>1k_S', "med_s", "med_S", "dy_s", "dy_S", 'n_s', 'n_S'))
tot = np.zeros(6)
for k in keys:
    a = stats(A[k], fac); b = stats(B[k], 1.0 / npart)
    r = lambda p, q: p / q if q else 0.
    du = r(a[1], b[1]) * np.hypot(a[9], b[9])   # statistical error of the U ratio
    print('%-9s %8.4f %8.4f %6.3f %9.2f %9.2f %6.3f %6.3f %7.1f %7.1f %6.3f %6.3f %7.1f %7.1f %6.1f %6.1f %8d %8d' % (k,
          a[0], b[0], r(a[0], b[0]), a[1], b[1], r(a[1], b[1]), du, a[2], b[2], a[3], b[3], a[6], b[6], a[7], b[7], a[8], b[8]))
    tot += [a[0], b[0], a[1], b[1], a[8], b[8]]
print('%-9s %8.4f %8.4f %6.3f %9.2f %9.2f %6.3f %s %8d %8d' % ('total', tot[0], tot[1], tot[0] / tot[1],
      tot[2], tot[3], tot[2] / tot[3], ' ' * 76, tot[4], tot[5]))
