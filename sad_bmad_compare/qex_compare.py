#!/usr/bin/env python3
"""Compare SAD and Bmad quantum excitation by region, each projected on its own normal modes.
Usage: qex_compare.py sad_qex.txt bmad_regions.txt circumference [mode: 0 = a, 1 = b (default)]
sad_cum.txt: SAD excitation from each boundary to the end of the ring (Region->{a,n}), header # DR # EMIT # N # M
(sad/qex_dump.sad).
bmad_regions.txt: from qex_dump (header # alpha_damp # emit_6d # M)."""
import sys, numpy as np
S=np.zeros((6,6))
for k in range(3): S[2*k,2*k+1]=1; S[2*k+1,2*k]=-1
def normal_matrix(M):
    w,v=np.linalg.eig(M)
    used=[]; cols=[None]*3
    for i in range(6):
        if i in used or w[i].imag<=0: continue
        vi=v[:,i]
        n=(vi.conj()@S@vi)          # purely imaginary
        if n.imag>0: vi=vi.conj(); n=n.conjugate()
        vi=vi/np.sqrt(abs(n.imag)/2)
        amp=[abs(vi[0])**2+abs(vi[1])**2, abs(vi[2])**2+abs(vi[3])**2, abs(vi[4])**2+abs(vi[5])**2]
        m=int(np.argmax(amp)); cols[m]=vi; used.append(i)
    W=np.zeros((6,6))
    for m in range(3):
        W[:,2*m]=cols[m].real; W[:,2*m+1]=cols[m].imag
    if np.abs(W.T@S@W-S).max()>1e-6:   # fix orientation sign of each mode
        for m in range(3):
            blk=(W.T@S@W)[2*m:2*m+2,2*m:2*m+2]
            if blk[0,1]<0: W[:,2*m+1]*=-1
    return np.linalg.inv(W)
def q(N,D):
    X=N@D@N.T
    return np.array([(X[0,0]+X[1,1])/2,(X[2,2]+X[3,3])/2,(X[4,4]+X[5,5])/2])
hdr={}; cum=[]
for l in open(sys.argv[1]):
    p=l.split()
    if l.startswith('#'): hdr[p[1]]=np.array([float(x) for x in p[2:]]); continue
    cum.append((float(p[0]),p[1],np.array([float(x) for x in p[2:]]).reshape(6,6)))
NS=normal_matrix(hdr['M'].reshape(6,6)); aS=-hdr['DR']
L=float(sys.argv[3])
regs=[]
for j in range(len(cum)):
    E2=cum[j+1][2] if j+1<len(cum) else np.zeros((6,6))
    s2=cum[j+1][0] if j+1<len(cum) else L
    regs.append((cum[j][0],s2,cum[j][1],cum[j][2]-E2))
hb={}; rb=[]
for l in open(sys.argv[2]):
    p=l.split()
    if l.startswith('#'): hb[p[1]]=np.array([float(x) for x in p[2:]]); continue
    rb.append(np.array([float(x) for x in p[2:]]).reshape(6,6))
NB=normal_matrix(hb['M'].reshape(6,6)); aB=hb['alpha_damp']
NSg=hdr['N'].reshape(6,6)
qs=np.array([q(NS,r[3]) for r in regs]); qb=np.array([q(NB,d) for d in rb])
print('SAD : own N sum', qs.sum(0)[:2]/(2*aS[:2]), ' SAD NormalCoordinates', np.array([q(NSg,r[3]) for r in regs]).sum(0)[:2]/(2*aS[:2]), ' Emittances', hdr['EMIT'][:2])
print('Bmad: own N sum', qb.sum(0)[:2]/(2*aB[:2]), ' emit_6d', hb['emit_6d'][:2])
k=int(sys.argv[4]) if len(sys.argv)>4 else 1
eS=qs[:,k]/(2*aS[k]); eB=qb[:,k]/(2*aB[k])
print(f'\nmode {"ab"[k]}\n{"s1":>9} {"s2":>9} {"first":<11} {"SAD":>11} {"Bmad":>11} {"diff":>10} {"Bmad/SAD-1":>10}')
for r,a,b in zip(regs,eS,eB):
    rel=b/a-1 if abs(a)>1e-6*abs(eS).max() else float('nan')
    print(f'{r[0]:9.3f} {r[1]:9.3f} {r[2]:<11} {a:11.4e} {b:11.4e} {b-a:10.2e} {rel:10.4f}')
print(f'{"total":>31} {eS.sum():11.4e} {eB.sum():11.4e} {eB.sum()-eS.sum():10.2e} {eB.sum()/eS.sum()-1:10.4f}')
print('\nalpha SAD', aS[:3], ' Bmad', aB[:3], ' Bmad/SAD-1', aB[:3]/aS[:3]-1)
groups={'IP-3..+3 m':lambda s:s<3 or s>L-3,'rest':lambda s:True}
done=set()
for g,f in groups.items():
    idx=[i for i,r in enumerate(regs) if i not in done and f(r[0])]; done|=set(idx)
    a=qs[idx,k].sum(); b=qb[idx,k].sum()
    print(f'{g:16} q SAD {a:.5e} Bmad {b:.5e} ratio-1 {b/a-1:+.4f}   eps SAD {eS[idx].sum():.4e} Bmad {eB[idx].sum():.4e}')
