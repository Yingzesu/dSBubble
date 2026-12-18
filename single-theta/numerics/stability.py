# re-evaluate direct integrals at P1 for every regulator point with dps=72 and shifted quadrature breakpoints
import sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))

from fractions import Fraction as Fr
from multiprocessing import Pool
from scan import WIN, KIN
OUT=str(ROOT/'stability.jsonl')
def work(j):
    import mpmath as mp, direct as H
    W,e,d,t=j; mp.mp.dps=72
    E=Fr(e); D=Fr(d); eps=mp.mpf(E.numerator)/E.denominator; dl=mp.mpf(D.numerator)/D.denominator
    u,v=KIN['P1']; k1=mp.mpf(12); k2=mp.mpf(4)
    orig=H.integrate
    def integ(f,breaks,verbose=False,fw=None):   # different breakpoints: 1, 2, 3, k2, 7, k1, 30, 100
        return orig(f,[mp.mpf(3),k2,mp.mpf(7),k1,mp.mpf(30),mp.mpf(100)],verbose,fw)
    H.integrate=integ
    x,err=H.T(*t,k1,k2,eps,eps*dl); x=mp.mpc(x)
    with open(OUT,'a') as fh: fh.write(json.dumps(dict(W=W,eps=e,dl=d,t=t,val=[mp.nstr(x.real,70),mp.nstr(x.imag,70)]))+'\n')
if __name__=='__main__':
    J=[(W,str(e),str(d),t) for W,w in WIN.items() for e in w['eps'] for d in w['dl'] for t in w['T']]
    if Path(OUT).exists():
        completed={(r['W'],r['eps'],r['dl'],tuple(r['t'])) for r in map(json.loads,Path(OUT).read_text().splitlines())}
        J=[j for j in J if j not in completed]
    with Pool(2) as p: list(p.imap_unordered(work,J))
