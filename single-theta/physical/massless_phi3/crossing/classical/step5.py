import sys,pickle,itertools; sys.path.insert(0,'.')
from sym import *
from sympy.polys.matrices import DomainMatrix
import mpmath as mp; mp.mp.dps=40
exec(open('step4.py').read().split("w3=[k")[0])   # helpers: li2sym, li3sym, pick_basis, vecs, cands
ch3=pickle.load(open('ch3.pkl','rb'))
X3=list(dict.fromkeys(sp.simplify(cands[j][0]) for j in ch3)); print('distinct Li3 args',len(X3))
NL=len(LET)
w3=[k for k,(s,w) in Fs.items() if w==3]; w2=[k for k,(s,w) in Fs.items() if w==2]; w1=[k for k,(s,w) in Fs.items() if w==1]
# --- Li3 coefficients for each weight-3 F (exact, via rho3) ---
def solve_in(colsyms,target_syms,proj=lambda s:s):
    C=[proj(s) for s in colsyms]; T=[proj(s) for s in target_syms]
    idx=sorted(set(k for s in C+T for k in s))
    A=sp.Matrix(vecs(C,idx)).T  # rows idx, cols basis
    B=sp.Matrix(vecs(T,idx)).T
    Ad=DomainMatrix.from_Matrix(A.row_join(B)).convert_to(sp.QQ)
    R,piv=Ad.rref(); R=R.to_Matrix()
    nc=A.shape[1]
    assert all(p<nc for p in piv), 'target not in span'
    sol=[[0]*nc for _ in range(B.shape[1])]
    for r,p in enumerate(piv):
        for t in range(B.shape[1]): sol[t][p]=R[r,nc+t]
    return sol,piv
li3cols=[li3sym(x) for x in X3]
a3,_=solve_in(li3cols,[Fs[k][0] for k in w3],rho)
R3=[]
for k,a in zip(w3,a3):
    r=Fs[k][0]
    for x,ax in zip(li3cols,a):
        if ax: r=add(r,scal(x,ax),-1)
    R3.append(r)
assert all(not rho(r) for r in R3)
# --- Li2 basis: from rho2 of slot-extractions of R3 and of weight-2 F ---
def slot_last(s,c): return {k[:-1]:v for k,v in s.items() if k[-1]==c}
t2=[Fs[k][0] for k in w2]+[slot_last(r,c) for r in R3 for c in range(NL)]
t2=[t for t in t2 if rho(t)]
y2c=[c for c in cands]
li2s=[li2sym(c[0]) for c in y2c]
ch2,r,rT=pick_basis(li2s,t2,rho)
Y2=[y2c[j][0] for j in ch2]
# make the Li2 basis closed under E1<->E2 where possible: (E2+1)/(E1+E2) -> (E1-1)/(E1+E2)?? no: use 1-x relations
_rep={sp.simplify((E2-1)/(E1+E2)):(E1+1)/(E1+E2)}
if "--symmetric" in sys.argv:
    Y2=[_rep.get(sp.simplify(y),y) for y in Y2]
# check independence mod products
_M=sp.Matrix(vecs([rho(li2sym(y)) for y in Y2],sorted(set(k for y in Y2 for k in rho(li2sym(y))))))
print('Li2 basis after symmetrisation, rank',DomainMatrix.from_Matrix(_M).convert_to(sp.QQ).rank(),'of',len(Y2))
print('Li2 basis: rank',rT,'chosen',len(ch2)); [print('   Li2(',y,')') for y in Y2]
# --- product columns ---
logs=[{(i,):1} for i in range(NL)]
cols3=[('Li2log',y,i,smul(li2sym(y),logs[i])) for y in Y2 for i in range(NL)]
cols3+=[('log3',(i,j,k),None,smul(smul(logs[i],logs[j]),logs[k])) for i in range(NL) for j in range(i,NL) for k in range(j,NL)]
# keep independent subset (pivots), preferring Li2log first
idx=sorted(set(kk for c in cols3 for kk in c[3]))
M=sp.Matrix(vecs([c[3] for c in cols3],idx)).T
_,piv=DomainMatrix.from_Matrix(M).convert_to(sp.QQ).rref()
cols3=[cols3[p] for p in piv]
b3,_=solve_in([c[3] for c in cols3],R3)
cols2=[('Li2',y,None,li2sym(y)) for y in Y2]+[('log2',(i,j),None,smul(logs[i],logs[j])) for i in range(NL) for j in range(i,NL)]
idx=sorted(set(kk for c in cols2 for kk in c[3]))
M=sp.Matrix(vecs([c[3] for c in cols2],idx)).T
_,piv=DomainMatrix.from_Matrix(M).convert_to(sp.QQ).rref(); cols2=[cols2[p] for p in piv]
b2,_=solve_in([c[3] for c in cols2],[Fs[k][0] for k in w2])
b1,_=solve_in(logs,[Fs[k][0] for k in w1])
pickle.dump(dict(X3=X3,Y2=Y2,a3=a3,b3=b3,cols3=[c[:3] for c in cols3],b2=b2,cols2=[c[:3] for c in cols2],b1=b1,w3=w3,w2=w2,w1=w1),open('fit_symbol.pkl','wb'))
print('symbol fits done: weight3',len(w3),'weight2',len(w2),'weight1',len(w1))
