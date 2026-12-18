# numerics: fix pi^2 log, zeta3 (weight 3) and pi^2 (weight 2) beyond-symbol terms; verify
import sys,pickle; sys.path.insert(0,'.')
from sym import *
import mpmath as mp; mp.mp.dps=40
mons,Fs,gens,Gsym=pickle.load(open('step2.pkl','rb'))
PTS,gv=pickle.load(open('gvals.pkl','rb'))
f=pickle.load(open('fit_symbol.pkl','rb'))
NL=len(LET)
def Lval(i,P): return mp.log(mp.mpf(LET[i].subs({E1:P[0],E2:P[1]})))
def xval(x,P): return mp.mpf(sp.Rational(x.subs({E1:P[0],E2:P[1]})))
def Fnum(key,P):
    gpart,cl=key; r=mp.log(2)**cl
    for g,k in gpart: r*=gv[(P,g)]**k
    return r
def cl3(t,a,b,P):
    r=sum(ax*mp.polylog(3,xval(x,P)) for x,ax in zip(f['X3'],a) if ax)
    for (typ,y,i),bb in zip(f['cols3'],b):
        if not bb: continue
        if typ=='Li2log': r+=bb*mp.polylog(2,xval(y,P))*Lval(i,P)
        else: r+=bb*Lval(y[0],P)*Lval(y[1],P)*Lval(y[2],P)
    return r
def cl2(b,P):
    r=0
    for (typ,y,_),bb in zip(f['cols2'],b):
        if not bb: continue
        r+= bb*(mp.polylog(2,xval(y,P)) if typ=='Li2' else Lval(y[0],P)*Lval(y[1],P))
    return r
def cl1(b,P): return sum(bb*Lval(i,P) for i,bb in enumerate(b) if bb)
fitP=PTS[:11]; testP=PTS[11:]
def rat(x):
    q=mp.identify(x,tol=mp.mpf(10)**-25) if abs(x)>1e-30 else '0'
    return sp.nsimplify(q) if q else None
const3=[];worst=0
for key,a,b in zip(f['w3'],f['a3'],f['b3']):
    rows=[[mp.pi**2*Lval(i,P) for i in range(1,NL)]+[1] for P in fitP]
    rhs=[Fnum(key,P)-cl3(key,a,b,P) for P in fitP]
    sol=mp.lu_solve(mp.matrix(rows[:NL]),mp.matrix(rhs[:NL]))
    q=[sp.Integer(0)]+[sp.nsimplify(mp.nstr(s,30),rational=True,tolerance=1e-20) for s in sol[:NL-1]]
    K=sol[NL-1]
    rel=mp.pslq([K,mp.zeta(3),mp.pi**2*mp.log(2)],maxcoeff=10**6,maxsteps=10**6) if abs(K)>1e-30 else [1,0,0]
    assert rel and rel[0]!=0,(key,K)
    q[0]=sp.Rational(-rel[2],rel[0]); q.append(sp.Rational(-rel[1],rel[0]))
    for P in fitP+testP:
        res=Fnum(key,P)-cl3(key,a,b,P)-sum(mp.mpf(sp.Rational(q[i]))*mp.pi**2*Lval(i,P) for i in range(NL))-mp.mpf(sp.Rational(q[NL]))*mp.zeta(3)
        worst=max(worst,abs(res))
    const3.append(q)
assert worst < mp.mpf('1e-28')
print('weight-3 worst residual after constants:',mp.nstr(worst,5))
const2=[];worst=0
for key,b in zip(f['w2'],f['b2']):
    P=fitP[0]; c=(Fnum(key,P)-cl2(b,P))/mp.pi**2
    q=sp.nsimplify(mp.nstr(c,30),rational=True,tolerance=1e-20)
    for P in PTS: worst=max(worst,abs(Fnum(key,P)-cl2(b,P)-mp.mpf(sp.Rational(q))*mp.pi**2))
    const2.append(q)
assert worst < mp.mpf('1e-28')
print('weight-2 worst residual:',mp.nstr(worst,5))
worst=0
for key,b in zip(f['w1'],f['b1']):
    for P in PTS: worst=max(worst,abs(Fnum(key,P)-cl1(b,P)))
assert worst < mp.mpf('1e-28')
print('weight-1 worst residual:',mp.nstr(worst,5))
pickle.dump((const3,const2),open('consts.pkl','wb'))
print('denominators of fitted constants:',sorted(set(sp.Rational(x).q for q in const3 for x in q)|set(sp.Rational(x).q for x in const2)))
