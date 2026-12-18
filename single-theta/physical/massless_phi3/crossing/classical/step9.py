import pickle,sympy as sp,sys; sys.path.insert(0,'.')
from sym import LET,LNAME,E1,E2
terms,gens,X3,Y2=pickle.load(open('classical_S0.pkl','rb'))
pair,unp,gmap=pickle.load(open('sym8.pkl','rb'))
sw={E1:E2,E2:E1}
def swc(c): return sp.factor(sp.together(c.subs(sw,simultaneous=True)))
rep={g:gmap[g] for g in gens if gmap[g] is not None}
coef={mo:c for mo,c in pair}
A=[];B=[];done=set()
for mo,c in pair:
    if mo in done: continue
    ms=sp.expand(mo.subs(rep,simultaneous=True))
    if ms==mo:
        B.append((mo,c)); done.add(mo); continue
    cs=coef.get(ms,0)
    r=sp.factor(sp.together(cs-swc(c)))
    A.append((mo,c)); done|={mo,ms}
    if r!=0: B.append((ms,r))
B+=unp
print('A terms',len(A),' B terms',len(B),' total',len(A)+len(B))
selfsym=sum(1 for mo,c in B if mo in coef and sp.expand(mo.subs(rep,simultaneous=True))==mo)
print(' of B: self-symmetric functions',selfsym,' mismatch residues',len(B)-selfsym-len(unp),' non-swap-closed',len(unp))
pickle.dump((A,B),open('AB.pkl','wb'))
