from pathlib import Path
ROOT = Path(__file__).resolve().parent
import json, mpmath as mp
mp.mp.dps=75
c=lambda v: mp.mpc(mp.mpf(v[0]),mp.mpf(v[1]))
A={}
for l in open(ROOT/'results.jsonl'):
    r=json.loads(l)
    if r['kind']=='T' and r['P']=='P1': A[(r['W'],r['eps'],r['dl'],tuple(r['t']))]=c(r['val'])
worst=-99; n=0
for l in open(ROOT/'stability.jsonl'):
    r=json.loads(l); k=(r['W'],r['eps'],r['dl'],tuple(r['t']))
    d=abs(c(r['val'])/A[k]-1); n+=1
    worst=max(worst,float(mp.log10(d)) if d>0 else -99)
print('stability: %d integrals re-evaluated at dps 72 with different quadrature breakpoints; worst log10 rel change = %.1f'%(n,worst))
