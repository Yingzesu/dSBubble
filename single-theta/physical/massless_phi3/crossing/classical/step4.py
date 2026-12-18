import sys,pickle,itertools; sys.path.insert(0,'.')
from sym import *
from sympy.polys.matrices import DomainMatrix
from fractions import Fraction
mons,Fs,gens,Gsym=pickle.load(open('step2.pkl','rb'))
cands=pickle.load(open('cands.pkl','rb'))
NL=len(LET)
def li2sym(x): 
    a=fac(1-x); b=fac(x); return scal(tens([a,b]),-1)
def li3sym(x):
    a=fac(1-x); b=fac(x); return scal(tens([a,b,b]),-1)
def logsym(i): return {(i,):1}
# order candidates by preference: |x|<=1 first, then fewer letters
cands=sorted(cands,key=lambda t:(not t[1],t[2],len(str(t[0]))))
def vecs(syms,idx):
    return [[sy.get(k,0) for k in idx] for sy in syms]
def pick_basis(colsyms,targets,proj):
    P=[proj(s) for s in colsyms]; T=[proj(s) for s in targets]
    idx=sorted(set(k for s in T for k in s))
    pos={k:n for n,k in enumerate(idx)}
    Tm=sp.Matrix(vecs(T,idx))
    rT=DomainMatrix.from_Matrix(Tm).convert_to(sp.QQ).rank()
    N=DomainMatrix.from_Matrix(Tm).convert_to(sp.QQ).nullspace().to_Matrix()  # rows n with Tm*n=0  -> need left/annihilator of row space
    # annihilator of row space = nullspace of Tm (vectors n with t.n=0 for all rows t)
    chosen=[];rows=[];cur=0
    for j,s in enumerate(P):
        if not s or any(k not in pos for k in s): continue
        c=sp.Matrix([[s.get(k,0) for k in idx]])
        if N.shape[0] and any(x!=0 for x in (N*c.T)): continue
        trial=rows+[list(c)]
        r=DomainMatrix.from_Matrix(sp.Matrix(trial)).convert_to(sp.QQ).rank()
        if r>cur:
            rows=trial;cur=r;chosen.append(j)
            if cur==rT: break
    # phase 2: add columns outside span(T) until span(T) is contained in span(chosen)
    Trows=vecs(T,idx)
    def rk(M): return DomainMatrix.from_Matrix(sp.Matrix(M)).convert_to(sp.QQ).rank() if M else 0
    idx2=sorted(set(k for s in P+T for k in s)); pos2={k:n for n,k in enumerate(idx2)}
    def row(s): return [s.get(k,0) for k in idx2]
    rows2=[row(P[j]) for j in chosen]; Tr2=[row(t) for t in T]
    gap=rk(rows2+Tr2)-rk(rows2)
    for j,s in enumerate(P):
        if gap==0: break
        if j in chosen or not s: continue
        trial=rows2+[row(s)]
        if rk(trial)==len(trial):
            g=rk(trial+Tr2)-rk(trial)
            if g<gap: rows2=trial; chosen.append(j); gap=g
    rest=[j for j in range(len(P)) if j not in chosen and P[j]]
    done=False
    while gap>0 and not done:
        done=True
        for a in range(len(rest)):
            for b in range(a+1,len(rest)):
                trial=rows2+[row(P[rest[a]]),row(P[rest[b]])]
                if rk(trial)<len(trial): continue
                g=rk(trial+Tr2)-rk(trial)
                if g<gap:
                    rows2=trial; chosen+= [rest[a],rest[b]]; gap=g; done=False; break
            if not done: break
        rest=[j for j in rest if j not in chosen]
    print('phase-2 remaining gap',gap)
    return chosen,cur,rT
w3=[k for k,(s,w) in Fs.items() if w==3]
w2=[k for k,(s,w) in Fs.items() if w==2]
T3=[Fs[k][0] for k in w3]
li3s=[li3sym(c[0]) for c in cands]
ch3,r,rT=pick_basis(li3s,T3,rho)
print('Li3 basis: rank of rho3(targets)=',rT,' chosen',len(ch3),' span',r)
for j in ch3: print('   Li3(',cands[j][0],')')
pickle.dump(ch3,open('ch3.pkl','wb'))
