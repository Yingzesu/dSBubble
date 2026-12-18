from pathlib import Path
ROOT = Path(__file__).resolve().parent
import json, mpmath as mp
from fractions import Fraction as Fr
mp.mp.dps=60
R=[json.loads(l) for l in open(ROOT/'results.jsonl')]
F={};T={};B={}
c=lambda v: mp.mpc(mp.mpf(v[0]),mp.mpf(v[1]))
for r in R:
    key=(r['W'],r['eps'],r['dl'])
    if r['kind']=='F': F[key+(r['P'],)]=( [c(x) for x in r['val']],[c(x) for x in r['val125']] )
    elif r['kind']=='T': T[key+(r['P'],tuple(r['t']))]=c(r['val'])
    else: B[key+(tuple(r['t']),)]=c(r['val'])
KIN={'P1':(Fr(1,3),Fr(1,4)),'P2':(Fr(1,5),Fr(1,6)),'P3':(Fr(1,2),Fr(1,3)),'P4':(Fr(1,4),Fr(1,2))}
COMPS={'W+':[2,3,5,6,7,8,10],'W-':[3,4,7,8,9,10],'W1':[1,5,6]}
rows=[]
for (W,e,d,P),(fr,fr2) in sorted(F.items()):
    E=mp.mpf(Fr(e).numerator)/Fr(e).denominator; D=mp.mpf(Fr(d).numerator)/Fr(d).denominator; rho=E*D
    u,v=KIN[P]; k1=mp.mpf(1)/(mp.mpf(u.numerator)/u.denominator*mp.mpf(v.numerator)/v.denominator); k2=mp.mpf(v.denominator)/v.numerator; kt=k1+k2
    t=lambda *a: T.get((W,e,d,P,a))
    ct=lambda b1,b2: -mp.exp(-1j*mp.pi*rho)*mp.gamma(1+2*rho)*kt**(-1-2*rho)*B[(W,e,d,(b1,b2))]
    out={}
    try:
        if 1 in COMPS[W]: out[1]=(1-2*E)**2*kt/E**2*ct(1,1)
        if 2 in COMPS[W]: out[2]=(4*E-1)*kt/E*ct(1,2)
        if 3 in COMPS[W]: out[3]=kt*ct(2,2)
        if 4 in COMPS[W]: out[4]=D**2*E*(t(0,-1,1,2)-t(-1,0,1,2)-t(-1,-1,1,3))
        if 5 in COMPS[W]: out[5]=2*D*(2*E-1)*t(0,-1,1,1)
        if 6 in COMPS[W]: out[6]=2*D*(2*E-1)*t(-1,0,1,1)
        if 7 in COMPS[W]: out[7]=-D*E*t(0,-1,1,2)
        if 8 in COMPS[W]: out[8]=D*E*t(-1,0,1,2)
        if 9 in COMPS[W]: out[9]=D**2*E*(-t(-1,-1,0,3)+(4*E-1)*t(-1,-1,1,2))
        if 10 in COMPS[W]: out[10]=D**2*E**2*t(-1,-1,2,2)
    except (TypeError,KeyError):
        continue
    for i,x in out.items():
        rel=abs(x/fr[i-1]-1); tr=abs(fr2[i-1]/fr[i-1]-1)
        rows.append(dict(W=W,eps=e,dl=d,P=P,f=i,rel=float(mp.log10(rel)) if rel>0 else -99,trunc=float(mp.log10(tr)) if tr>0 else -99,
                         direct=mp.nstr(x,20)))
json.dump(rows,open(ROOT/'compare_recomputed.json','w'),indent=0)
print('n comparisons',len(rows))
if rows:
    print('worst log10 rel diff', max(r['rel'] for r in rows), ' worst Frob truncation est', max(r['trunc'] for r in rows))
    import collections
    byf=collections.defaultdict(list)
    for r in rows: byf[r['f']].append(r['rel'])
    for f in sorted(byf): print('f%d: n=%d  max log10 rel=%.1f  min=%.1f'%(f,len(byf[f]),max(byf[f]),min(byf[f])))
