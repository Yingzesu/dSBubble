import sys,pickle,itertools; sys.path.insert(0,'.')
from sym import *
from sympy.polys.matrices import DomainMatrix
res,gm=pickle.load(open('../S.pkl','rb'))
d=sp.Symbol('delta')
Gsym={sp.Symbol(k):parse_gpl(s) for k,s in gm.items()}
e=sp.expand(res[0])
gens=[g for g in Gsym if e.has(g)]+[sp.pi,sp.zeta(3),sp.log(2)]
P=sp.Poly(e,*gens)
Fs={}  # function-part key -> symbol
mons=[]
for m,c in P.terms():
    gpart=tuple((gens[i],m[i]) for i in range(len(gens)-3) if m[i])
    a,b,cl=m[-3],m[-2],m[-1]
    key=(gpart,cl)
    w=cl+sum(len(Gsym[g][0])*k for g,k in gpart)
    mons.append((key,a,b,c,w))
    if key not in Fs:
        s={():1}
        for g,k in gpart:
            for _ in range(k): s=smul(s,symG(*Gsym[g]))
        for _ in range(cl): s=smul(s,{(0,):1})
        Fs[key]=(s,w)
print('monomials',len(mons),' distinct function parts',len(Fs))
from collections import Counter
print('weights of function parts',Counter(w for s,w in Fs.values()))
print('constant prefactors (pi power, zeta3 power) with F weight:',Counter((a,b,w) for _,a,b,_,w in mons))
pickle.dump((mons,Fs,gens,Gsym),open('step2.pkl','wb'))
