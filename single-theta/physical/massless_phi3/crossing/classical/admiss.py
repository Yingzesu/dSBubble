import numpy as np, itertools, pickle, sys
sys.path.insert(0,'.')
from sym import *
rng=np.random.default_rng(3)
# 4 random points in region E1>E2>1 (+ check x<1 on many)
P=[(1+3*rng.random(),) for _ in range(4)]
pts=[]
for _ in range(4):
    e2=1+2*rng.random(); e1=e2*(1+2*rng.random()); pts.append((e1,e2))
def letvals(e1,e2): return np.array([2.0,e1,e2,e1-1,e1+1,e2-1,e2+1,e1+e2,e1-e2])
LV=np.array([np.log(letvals(*p)) for p in pts])   # 4 x 9
rngs=[range(-3,4)]+[range(-2,3)]*8
EX=np.indices(tuple(map(len,rngs)),dtype=np.int8).reshape(9,-1).T
EX += np.array([r.start for r in rngs],dtype=np.int8)
print('monomials',len(EX))
logs=np.einsum("ij,kj->ik",EX,LV)          # N x 4
key=np.round(logs[:,0],9)
order=np.argsort(key); ks=key[order]
hits=[]
X=np.exp(logs)    # |M| at pts, all letters positive -> M positive
for sgn in (1,-1):
    Y=1-sgn*X     # 1-x
    ok=np.all(Y!=0,axis=1)
    ly=np.log(np.abs(np.where(Y==0,1,Y)))
    k0=np.round(ly[:,0],9)
    pos=np.searchsorted(ks,k0)
    for j in np.nonzero(ok & (pos<len(ks)))[0]:
        p=pos[j]
        while p<len(ks) and abs(ks[p]-k0[j])<1e-8:
            m=order[p]
            if np.allclose(logs[m],ly[j],atol=1e-8):
                hits.append((sgn,j,m)); break
            p+=1
print('admissible pairs (numerical):',len(hits))
pickle.dump((EX,hits),open('admiss.pkl','wb'))
