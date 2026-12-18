import pickle,sys,random; sys.path.insert(0,'.')
from sym import *
EX,hits=pickle.load(open('admiss.pkl','rb'))
random.seed(5); pts=[]
while len(pts)<60:
    e2=1+random.random()*random.choice([0.02,1,5,50]); e1=e2*(1+random.random()*random.choice([0.02,1,5,50])); pts.append((e1,e2))
c=[]
for sgn,j,m in hits:
    ex=EX[j]
    x=sgn*sp.Mul(*[L**int(k) for L,k in zip(LET,ex)])
    if x.is_number: continue
    fac(1-x)  # exact check
    vs=[float(x.subs({E1:a,E2:b})) for a,b in pts]
    if all(t<1 for t in vs):
        c.append((x,max(abs(t) for t in vs)<=1,int(sum(abs(int(k)) for k in ex))))
print(len(c))
pickle.dump(c,open('cands.pkl','wb'))
