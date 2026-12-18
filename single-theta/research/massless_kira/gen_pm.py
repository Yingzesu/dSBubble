# Port of research/mixed/workspace.wl, but with independent time regulator rho = dl*ep (original had rho=ep).
import sympy as sp, itertools, os, sys, json
ep,dl,k1,k2=sp.symbols('ep dl k1 k2'); ks2=sp.Integer(1)
rho=dl*ep; d=3-2*ep
def J(n1,n2,b1,b2):
    if b1>b2: b1,b2=b2,b1
    return ('M',n1,n2,b1,b2)
def add(e,k,c): e[k]=e.get(k,0)+c
def mom(n1,n2,b1,b2,w):
    e={}; a1=n1+rho; a2=n2+rho
    if w==1:
        add(e,J(n1,n2,b1,b2),d-b1-sp.Rational(b2,2)); add(e,J(n1,n2,b1-2,b2+2),-sp.Rational(b2,2)); add(e,J(n1,n2,b1,b2+2),sp.Rational(b2,2)*ks2)
        for (dn,al) in [((1,0),a1),((0,1),a2)]:
            N1,N2=n1+dn[0],n2+dn[1]
            add(e,J(N1,N2,b1-1,b2),-al); add(e,J(N1,N2,b1-2,b2+1),-al/2); add(e,J(N1,N2,b1,b2-1),-al/2); add(e,J(N1,N2,b1,b2+1),al*ks2/2)
    else:
        add(e,J(n1,n2,b1,b2),d-sp.Rational(b1,2)-b2); add(e,J(n1,n2,b1+2,b2-2),-sp.Rational(b1,2)); add(e,J(n1,n2,b1+2,b2),sp.Rational(b1,2)*ks2)
        for (dn,al) in [((1,0),a1),((0,1),a2)]:
            N1,N2=n1+dn[0],n2+dn[1]
            add(e,J(N1,N2,b1,b2-1),-al); add(e,J(N1,N2,b1-1,b2),-al/2); add(e,J(N1,N2,b1+1,b2-2),-al/2); add(e,J(N1,N2,b1+1,b2),al*ks2/2)
    return e
def alg(n1,n2,b1,b2,w):
    e={}
    if w==1: add(e,J(n1-1,n2,b1,b2),1); add(e,J(n1,n2,b1-1,b2),-1); add(e,J(n1,n2,b1,b2-1),-1); add(e,J(n1,n2,b1,b2),-k1)
    if w==2: add(e,J(n1,n2-1,b1,b2),1); add(e,J(n1,n2,b1-1,b2),-1); add(e,J(n1,n2,b1,b2-1),-1); add(e,J(n1,n2,b1,b2),-k2)
    if w==3: add(e,J(n1-1,n2,b1,b2),1); add(e,J(n1,n2-1,b1,b2),-1); add(e,J(n1,n2,b1,b2),-(k1-k2))
    return e
def sortkey(k):
    n1,n2,b1,b2=k[1:]; L=[n1,n2,b1,b2]
    return (sum(1 for x in L if x<0),sum(map(abs,L)),abs(n1)+abs(n2),abs(b1)+abs(b2),n1,n2,b1,b2)
def build(outdir,rng,targets):
    E=[];seen=set()
    for n1,n2,b1,b2 in itertools.product(rng,rng,rng,rng):
        for e in [mom(n1,n2,b1,b2,1),mom(n1,n2,b1,b2,2),alg(n1,n2,b1,b2,1),alg(n1,n2,b1,b2,2),alg(n1,n2,b1,b2,3)]:
            e={k:sp.factor(sp.expand(v)) for k,v in e.items() if sp.expand(v)!=0}
            if not e: continue
            key=tuple(sorted((k,str(v)) for k,v in e.items()))
            if key in seen: continue
            seen.add(key); E.append(e)
    ints=set(targets)
    for e in E: ints.update(e.keys())
    ints=sorted(ints,key=sortkey); num={k:i+1 for i,k in enumerate(ints)}
    os.makedirs(outdir+'/userSystem',exist_ok=True)
    with open(outdir+'/userSystem/ibp.kira','w') as f:
        for e in E:
            for k,v in e.items(): f.write(f"{num[k]}*({str(v).replace('**','^').replace(' ','')})\n")
            f.write("\n")
    with open(outdir+'/list','w') as f:
        for t in sorted(num[t] for t in targets): f.write(f"{t}\n")
    json.dump({str(num[k]):list(k) for k in ints},open(outdir+'/intmap.json','w'))
    open(outdir+'/jobs.yaml','w').write(open('pp1/jobs.yaml').read())
    print(outdir,'equations',len(E),'integrals',len(ints),'targets',len(targets))
tg=set()
for n1,n2,b1,b2 in itertools.product(range(-3,1),range(-3,1),range(1,4),range(1,4)): tg.add(J(n1,n2,b1,b2))
for k in [J(0,0,1,3),J(1,0,1,2),J(0,1,1,2),J(1,0,1,1),J(0,1,1,1),J(0,0,0,3),J(0,0,1,2),J(0,0,2,2)]: tg.add(k)
build(sys.argv[1],range(-4,7),sorted(tg,key=sortkey))
