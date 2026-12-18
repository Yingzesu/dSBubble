# Build a Kira system = original IBPs + definitions of the paper basis F_i (lowest weights, become masters)
# + definition of the SK-sum piece Z (highest weight, the only target).
import json, sys, sympy as sp, shutil, os
sys.argv+=[]
src,dst,which=sys.argv[1],sys.argv[2],sys.argv[3]
import assemble as A
imap={int(k):tuple(v) for k,v in json.load(open(src+'/intmap.json')).items()}
rev={v:k for k,v in imap.items()}
fdef=A.fpp_def if which=='pp' else A.fpm_def
Z={k:v.subs({A.E1:A.k1,A.E2:A.k2}) for k,v in (A.Y if which=='pp' else A.X).items()}
if which=='pm': Z={k:sp.factor(sp.expand_func(sp.gammasimp(v/sp.gamma(A.rho)**2))) for k,v in Z.items()}  # X = Gamma(rho)^2 * Z
assert all(not c.has(sp.gamma) for c in Z.values())
nF=len(fdef); shift=nF
os.makedirs(dst+'/userSystem',exist_ok=True)
lines=open(src+'/userSystem/ibp.kira').read().split('\n')
out=[]
for l in lines:
    if '*(' in l:
        n,rest=l.split('*(',1); out.append(f"{int(n)+shift}*({rest}")
    else: out.append(l)
maxn=max(imap)+shift
def wr(eq):  # eq: dict num->coef
    s=''
    for n,c in eq.items(): s+=f"{n}*({str(sp.factor(c)).replace('**','^').replace(' ','')})\n"
    return s+'\n'
extra=''
for i,f in enumerate(fdef):
    eq={i+1:sp.Integer(-1)}
    for k,c in f.items(): eq[rev[k]+shift]=eq.get(rev[k]+shift,0)+c
    extra+=wr(eq)
eq={maxn+1:sp.Integer(-1)}
for k,c in Z.items(): eq[rev[k]+shift]=eq.get(rev[k]+shift,0)+c
extra+=wr(eq)
open(dst+'/userSystem/ibp.kira','w').write('\n'.join(out)+'\n'+extra)
open(dst+'/list','w').write(f"{maxn+1}\n")
shutil.copy(src+'/jobs.yaml',dst+'/jobs.yaml')
json.dump({'nF':nF,'Z':maxn+1},open(dst+'/meta.json','w'))
print('done',dst,nF,maxn+1)
