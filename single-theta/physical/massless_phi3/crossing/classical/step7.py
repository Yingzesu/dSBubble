import sys,pickle; sys.path.insert(0,'.')
from sym import *
import mpmath as mp; mp.mp.dps=40
mons,Fs,gens,Gsym=pickle.load(open('step2.pkl','rb'))
f=pickle.load(open('fit_symbol.pkl','rb')); const3,const2=pickle.load(open('consts.pkl','rb'))
PTS,gv=pickle.load(open('gvals.pkl','rb'))
d=sp.Symbol('delta')
NL=len(LET)
# abstract transcendental symbols
Li3s=[sp.Symbol('Li3_%d'%i) for i in range(len(f['X3']))]
Li2s=[sp.Symbol('Li2_%d'%i) for i in range(len(f['Y2']))]
Ls=[sp.Symbol('L_%s'%n.replace('+','p').replace('-','m')) for n in LNAME]
pi2,z3=sp.Symbol('PI2'),sp.Symbol('Z3')
Y2i={sp.srepr(y):n for n,y in enumerate(f['Y2'])}
clF={}
for key,a,b,q in zip(f['w3'],f['a3'],f['b3'],const3):
    e=sum(ax*Li3s[i] for i,ax in enumerate(a) if ax)
    for (typ,y,i),bb in zip(f['cols3'],b):
        if bb: e+= bb*(Li2s[Y2i[sp.srepr(y)]]*Ls[i] if typ=='Li2log' else Ls[y[0]]*Ls[y[1]]*Ls[y[2]])
    e+= sum(q[i]*pi2*Ls[i] for i in range(NL))+q[NL]*z3
    clF[key]=e
for key,b,q in zip(f['w2'],f['b2'],const2):
    e=q*pi2
    for (typ,y,_),bb in zip(f['cols2'],b):
        if bb: e+= bb*(Li2s[Y2i[sp.srepr(y)]] if typ=='Li2' else Ls[y[0]]*Ls[y[1]])
    clF[key]=e
for key,b in zip(f['w1'],f['b1']): clF[key]=sum(bb*Ls[i] for i,bb in enumerate(b) if bb)
for key,(s,w) in Fs.items():
    if w==0: clF[key]=sp.Integer(1)
# combine
u_,v_=sp.symbols('u v'); sub={u_:E2/E1,v_:1/E2}
S=0
for key,a,b,c,w in mons:
    S+= sp.together(c.subs(sub))*pi2**(a//2)*z3**b*clF[key]
    assert a%2==0
S=sp.expand(S)
atoms=Li3s+Li2s+Ls+[pi2,z3]
Pl=sp.Poly(S,*[x for x in atoms if S.has(x)])
terms=[(m,sp.factor(sp.together(c))) for m,c in Pl.terms()]
print('classical S0: number of distinct transcendental monomials:',len(terms))
from collections import Counter
def kind(m):
    g=Pl.gens; ks=[str(g[i]) for i,k in enumerate(m) for _ in range(k)]
    if any(k.startswith('Li3') for k in ks): return 'Li3'
    if any(k.startswith('Li2') for k in ks): return 'Li2*'
    if 'Z3' in ks: return 'zeta3'
    if 'PI2' in ks: return 'pi2*'
    return 'logs^%d'%len(ks)
print(Counter(kind(m) for m,_ in terms))
pickle.dump((terms,Pl.gens,f['X3'],f['Y2']),open('classical_S0.pkl','wb'))
# numerical check vs GPL S0
res=pickle.load(open('../S.pkl','rb'))[0][0]
gm=pickle.load(open('../S.pkl','rb'))[1]
for P in PTS[-3:]:
    dv=sp.Rational(3,7)
    num=mp.mpf(0)
    gsub={sp.Symbol(k):gv[(P,sp.Symbol(k))] for k in gm}
    ref=sp.N(res.subs({sp.Symbol('delta'):dv,u_:P[1]/P[0],v_:1/P[1]}).subs(gsub),40)
    vals={pi2:mp.pi**2,z3:mp.zeta(3)}
    for i,x in enumerate(f['X3']): vals[Li3s[i]]=mp.polylog(3,mp.mpf(sp.Rational(x.subs({E1:P[0],E2:P[1]}))))
    for i,y in enumerate(f['Y2']): vals[Li2s[i]]=mp.polylog(2,mp.mpf(sp.Rational(y.subs({E1:P[0],E2:P[1]}))))
    for i,L in enumerate(LET): vals[Ls[i]]=mp.log(mp.mpf(sp.Rational(L.subs({E1:P[0],E2:P[1]}))))
    tot=mp.mpf(0)
    for m,c in terms:
        cc=mp.mpf(sp.Rational(c.subs({d:dv,E1:P[0],E2:P[1]})))
        for g,k in zip(Pl.gens,m): cc*=vals[g]**k
        tot+=cc
    assert abs(tot-mp.mpf(ref)) < mp.mpf('1e-28')
    print('point',P,' GPL:',mp.nstr(mp.mpf(ref),20),' classical:',mp.nstr(tot,20),' diff',mp.nstr(tot-mp.mpf(ref),3))
