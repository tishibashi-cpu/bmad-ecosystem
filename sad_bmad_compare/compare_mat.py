#!/usr/bin/env python3
"""Element-by-element 4x4 transfer-matrix comparison: SAD TransferMatrix[i,i+1] vs Bmad ele.mat6.
Usage: compare_mat.py sad_mat.dat bmad_mat.txt [ntop]"""
import sys, re
import numpy as np

def read_sad(fn):
    out = []
    for l in open(fn):
        p = l.split()
        out.append((p[1], p[2], float(p[3]), np.array([float(x) for x in p[4:20]]).reshape(4, 4)))
    return out

def read_bmad(fn):
    L = [l.rstrip('\n') for l in open(fn)]
    out = []
    for a, b in zip(L[0::2], L[1::2]):
        n, s = [x.strip() for x in a.split(';')]
        q = [x.strip() for x in b.split(';')]
        m = np.array([float(x) for x in q[1:]]).reshape(6, 6)
        out.append((n, float(s), q[0], m))
    return out

base = lambda n: re.split(r'[#\\.]', n)[0].upper()
sad = read_sad(sys.argv[1]); bm = read_bmad(sys.argv[2]); ntop = int(sys.argv[3]) if len(sys.argv) > 3 else 25
# anchors: SAD entrance of element i == Bmad exit of element k-1 (same name and s)
anchors, j = [(0, 0)], 1
for i, (name, typ, ssad, M) in enumerate(sad):
    k = j
    while k < len(bm) and k < j + 50 and not (base(bm[k][0]) == base(name) and abs(bm[k-1][1] - ssad) < 1e-3): k += 1
    if k >= len(bm) or k >= j + 50: continue
    if i > anchors[-1][0]: anchors.append((i, k - 1))
    j = k + 1
res = []
for (i0, k0), (i1, k1) in zip(anchors[:-1], anchors[1:]):
    M = np.eye(4); P = np.eye(4)
    for ii in range(i0, i1): M = sad[ii][3] @ M
    for kk in range(k0 + 1, k1 + 1): P = bm[kk][3][:4, :4] @ P
    d = np.abs(P - M).max()
    res.append((d, '+'.join(sad[ii][0] for ii in range(i0, i1))[:40], sad[i0][1], bm[k1][2], sad[i0][2],
                [bm[kk][0] for kk in range(k0 + 1, k1 + 1)][:4], M, P))
print(f'{len(res)} segments between {len(anchors)} common boundaries')
res.sort(key=lambda r: -r[0])
for d, name, typ, key, s, extra, M, P in res[:ntop]:
    print(f'{d:10.3e}  s={s:10.4f} {typ:6s} SAD:{name:40s} Bmad:{extra}')
if '-v' in sys.argv:
    for d, name, typ, key, s, extra, M, P in res[:5]:
        np.set_printoptions(precision=6, suppress=False, linewidth=150)
        print('==', name, '\nSAD\n', M, '\nBmad\n', P, '\ndiff\n', P - M)

# ---- tune sensitivity: replace one segment at a time (SAD -> Bmad) in the SAD one-turn matrix
def tunes(T):
    ev = np.linalg.eigvals(T)
    ph = sorted(set(round(abs(np.angle(e)) / 2 / np.pi, 12) for e in ev))
    return ph
segs = sorted(res, key=lambda r: r[4])
C = [np.eye(4)]
for r in segs: C.append(r[6] @ C[-1])
Tsad = C[-1]; Pall = np.eye(4)
for r in segs: Pall = r[7] @ Pall
print('\nfractional tunes (eigen-phase/2pi, unordered planes):')
print('  SAD segments :', tunes(Tsad))
print('  Bmad segments:', tunes(Pall))
t0 = np.array(tunes(Tsad)); out = []
for n, r in enumerate(segs):
    T = Tsad @ np.linalg.inv(C[n + 1]) @ r[7] @ C[n]
    dt = np.array(tunes(T)) - t0
    out.append((np.abs(dt).max(), dt, r[4], r[1]))
out.sort(key=lambda x: -x[0])
print('segments whose replacement shifts the tunes most:')
for m, dt, s, nm in out[:25]: print(f'  dQ={dt}  s={s:10.4f}  {nm}')
tot = sum(o[1] for o in out); print('  sum of single-segment shifts:', tot)
