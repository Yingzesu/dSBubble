# Independent fixed-regulator check: direct integrals (no subtraction; regulators chosen inside the
# convergence window of each component) vs arb Frobenius transport of the paper's boundary vector.
import sys, json, time, os
from pathlib import Path
ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from fractions import Fraction as Fr
from multiprocessing import Pool
OUT=str(ROOT/'results.jsonl')
WIN={
 'W+':dict(eps=[Fr(1,10),Fr(3,10),Fr(7,20)], dl=[Fr(1,2),Fr(3,2),Fr(7,2)],
           comps=[2,3,5,6,7,8,10], T=[(0,-1,1,1),(-1,0,1,1),(0,-1,1,2),(-1,0,1,2),(-1,-1,2,2)], B=[(1,2),(2,2)]),
 'W-':dict(eps=[Fr(-1,10),Fr(-1,5),Fr(-3,10)], dl=[Fr(-3,2),Fr(-3),Fr(-9,2)],
           comps=[3,4,7,8,9,10], T=[(0,-1,1,2),(-1,0,1,2),(-1,-1,1,3),(-1,-1,0,3),(-1,-1,1,2),(-1,-1,2,2)], B=[(2,2)]),
 'W1':dict(eps=[Fr(3,5),Fr(9,10)], dl=[Fr(1,3),Fr(7,6)],
           comps=[1,5,6], T=[(0,-1,1,1),(-1,0,1,1)], B=[(1,1)]),
}
KIN={'P1':(Fr(1,3),Fr(1,4)),'P2':(Fr(1,5),Fr(1,6)),'P3':(Fr(1,2),Fr(1,3)),'P4':(Fr(1,4),Fr(1,2))}
DPS=50
def jobs():
    J=[]
    for W,w in WIN.items():
        for e in w['eps']:
            for d in w['dl']:
                for b in w['B']: J.append(('B',W,str(e),str(d),None,b))
                for P in KIN:
                    J.append(('F',W,str(e),str(d),P,None))
                    for t in w['T']: J.append(('T',W,str(e),str(d),P,t))
    return J
def work(j):
    import mpmath as mp
    kind,W,e,d,P,t=j
    E=Fr(e); D=Fr(d)
    t0=time.time()
    if kind=='F':
        import sympy as sp
        from series import solve
        u,v=KIN[P]
        f,_=solve(sp.Rational(E.numerator,E.denominator),sp.Rational(D.numerator,D.denominator),sp.Rational(u.numerator,u.denominator),sp.Rational(v.numerator,v.denominator),N=150,prec_bits=420)
        f2,_=solve(sp.Rational(E.numerator,E.denominator),sp.Rational(D.numerator,D.denominator),sp.Rational(u.numerator,u.denominator),sp.Rational(v.numerator,v.denominator),N=125,prec_bits=420)
        val=[[x.real.mid().str(60,radius=False),x.imag.mid().str(60,radius=False)] for x in f]
        val2=[[x.real.mid().str(60,radius=False),x.imag.mid().str(60,radius=False)] for x in f2]
        res=dict(kind=kind,W=W,eps=e,dl=d,P=P,val=val,val125=val2)
    else:
        mp.mp.dps=DPS
        import direct as H
        eps=mp.mpf(E.numerator)/E.denominator; dl=mp.mpf(D.numerator)/D.denominator
        if kind=='B':
            x=H.bubble(t[0],t[1],eps,dl); err=0
        else:
            u,v=KIN[P]; u=mp.mpf(u.numerator)/u.denominator; v=mp.mpf(v.numerator)/v.denominator
            x,err=H.T(*t,1/(u*v),1/v,eps,eps*dl)
        x=mp.mpc(x)
        res=dict(kind=kind,W=W,eps=e,dl=d,P=P,t=t,val=[mp.nstr(x.real,DPS),mp.nstr(x.imag,DPS)],err=mp.nstr(err,3))
    res['time']=round(time.time()-t0,1)
    with open(OUT,'a') as fh: fh.write(json.dumps(res)+'\n')
    return 1
if __name__=='__main__':
    done=set()
    if os.path.exists(OUT):
        for line in open(OUT):
            r=json.loads(line); done.add((r['kind'],r['W'],r['eps'],r['dl'],r['P'],tuple(r['t']) if r.get('t') else None))
    J=[j for j in jobs() if j not in done]
    # put slow Frobenius jobs first interleaved
    J.sort(key=lambda j: 0 if j[0]=='F' else 1)
    print('jobs',len(J),flush=True)
    with Pool(2) as p:
        for i,_ in enumerate(p.imap_unordered(work,J,chunksize=1)):
            if i%20==0: print(i,flush=True)
