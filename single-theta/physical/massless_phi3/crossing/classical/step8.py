import pickle,sympy as sp,sys; sys.path.insert(0,'.')
from sym import LET,LNAME,E1,E2
terms,gens,X3,Y2=pickle.load(open('classical_S0.pkl','rb'))
d=sp.Symbol('delta'); sw={E1:E2,E2:E1}
def swp(x): return sp.simplify(x.subs(sw,simultaneous=True))
gmap={}
for g in gens:
    s=str(g)
    if s.startswith('Li3_'):
        x=swp(X3[int(s[4:])]); j=[k for k,y in enumerate(X3) if sp.simplify(y-x)==0]
        gmap[g]=sp.Symbol('Li3_%d'%j[0]) if j else None
    elif s.startswith('Li2_'):
        x=swp(Y2[int(s[4:])]); j=[k for k,y in enumerate(Y2) if sp.simplify(y-x)==0]
        gmap[g]=sp.Symbol('Li2_%d'%j[0]) if j else None
    elif s in ('PI2','Z3'): gmap[g]=g
    else:
        n=s[2:].replace('p','+').replace('m','-'); L=LET[LNAME.index(n)]; Ls=swp(L)
        j=[k for k,y in enumerate(LET) if sp.simplify(y-Ls)==0]
        gmap[g]=sp.Symbol('L_%s'%LNAME[j[0]].replace('+','p').replace('-','m')) if j else None
print('non-swap-closed atoms:',[str(g) for g in gens if gmap[g] is None], [ (X3+Y2) and '' ])
for g in gens:
    if gmap[g] is None:
        s=str(g); print('  ',s, X3[int(s[4:])] if s.startswith('Li3') else (Y2[int(s[4:])] if s.startswith('Li2') else ''))
pair=[];unp=[]
for m,c in terms:
    mono=sp.Mul(*[g**k for g,k in zip(gens,m)])
    (unp if any(gmap[g] is None for g,k in zip(gens,m) if k) else pair).append((mono,c))
P=sum(c*mo for mo,c in pair)
Psw=sum(swp(c)*mo.subs({g:gmap[g] for g in gens if gmap[g] is not None},simultaneous=True) for mo,c in pair)
diff=sp.expand(sp.together(P-Psw))
print('pairable terms',len(pair),' unpairable',len(unp),' pairable part symmetric by itself:',diff==0)
pickle.dump((pair,unp,gmap),open('sym8.pkl','wb'))
