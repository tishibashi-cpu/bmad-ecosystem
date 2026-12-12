#!/usr/bin/env python3
"""Compare SAD Twiss dump (from run_sad driver) with Tao 'show lat' dump.
Usage: compare_twiss.py sad_twiss.dat bmad_twiss.dat [out.csv]
SAD values are at element ENTRANCE; Tao values at element EXIT. Records are matched by s."""
import re, sys, bisect, math

SADMAP = {'BX':'beta_a','AX':'alpha_a','BY':'beta_b','AY':'alpha_b','NX':'phi_a','NY':'phi_b',
          'EX':'eta_a','EPX':'etap_a','EY':'eta_b','EPY':'etap_b','PEX':'eta_x','PEPX':'etap_x',
          'PEY':'eta_y','PEPY':'etap_y','DX':'orbit_x','DPX':'orbit_px','DY':'orbit_y','DPY':'orbit_py','S':'s'}

def read_sad(fn):
    lines = open(fn).read().splitlines()
    cols = lines[0][1:].split()[2:]
    recs = []
    for l in lines[1:]:
        p = l.split()
        d = {'name': p[1]}
        for c, x in zip(cols, p[2:]):
            d[SADMAP.get(c, c.lower())] = float(x.replace('Infinity', 'inf'))
        recs.append(d)
    return recs

def read_tao(fn):
    lines = open(fn).read().splitlines()
    cols = lines[0][1:].strip().split(';')
    recs = []
    for l in lines[1:]:
        p = [x.strip() for x in l.split(';')]
        d = {'name': p[0]}
        for c, x in zip(cols[1:], p[1:]): d[c] = float(x)
        recs.append(d)
    return recs

sad = read_sad(sys.argv[1]); tao = read_tao(sys.argv[2])
keys = ['beta_a','alpha_a','beta_b','alpha_b','phi_a','phi_b','eta_x','etap_x','eta_y','etap_y','orbit_x','orbit_px','orbit_y','orbit_py']
base = lambda n: re.split(r'[#\\.]', n)[0].upper()
# SAD record i = entrance of element i  <->  Bmad exit of the element before the matching Bmad element.
pairs, j, unmatched = [], 1, []
for i, r in enumerate(sad):
    if r['name'] == '$$$':
        pairs.append((r, tao[-1])); continue
    nm = base(r['name']); k = j
    while k < len(tao) and k < j + 200 and not (base(tao[k]['name']) == nm and abs(tao[k-1]['s'] - r['s']) < 1e-3): k += 1
    if k >= len(tao) or k >= j + 200: unmatched.append(r['name']); continue
    pairs.append((r, tao[k-1])); j = k + 1
worst = {k: (0, None) for k in keys}
out = open(sys.argv[3], 'w') if len(sys.argv) > 3 else None
if out: out.write('name,s_sad,s_bmad,' + ','.join(f'sad_{k},bmad_{k}' for k in keys) + '\n')
for r, b in pairs:
    if out: out.write(f"{r['name']},{r['s']},{b['s']}," + ','.join(f"{r[k]},{b[k]}" for k in keys) + '\n')
    for k in keys:
        if not math.isfinite(r[k]): continue
        dv = abs(b[k] / r[k] - 1) if k.startswith('beta') else abs(b[k] - r[k])
        if dv > worst[k][0]: worst[k] = (dv, (r['name'], round(r['s'], 4), r[k], b[k]))
print('unmatched SAD elements:', len(unmatched), unmatched[:10])
print(f'SAD records {len(sad)}, Tao records {len(tao)}, matched by name: {len(pairs)}')
print('circumference SAD %.9f  Bmad %.9f' % (sad[-1]['s'], tao[-1]['s']))
print('tunes  SAD: %.6f %.6f' % (sad[-1]['phi_a']/2/math.pi, sad[-1]['phi_b']/2/math.pi))
print('       Bmad: %.6f %.6f' % (tao[-1]['phi_a']/2/math.pi, tao[-1]['phi_b']/2/math.pi))
for k in keys:
    dv, w = worst[k]
    lab = 'max |rel|' if k.startswith('beta') else 'max |abs|'
    print(f'{k:8s} {lab} = {dv:.3e}  at {w}')
