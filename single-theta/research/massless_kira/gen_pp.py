# Port of research/ibp/ibp.wl (B-theta top + delta contact family) to Python, writing a Kira user system.
# sigma=+1. rho1=rho2=rho=dl*ep, d=3-2ep, ks2 kept symbolic.
import sympy as sp, itertools, os, sys, json
ep,dl,k1,k2=sp.symbols('ep dl k1 k2'); ks2=sp.Integer(1)
d=3-2*ep; rho1=rho2=dl*ep; s=1
def T(a1,a2,b1,b2):
    if b1>b2: b1,b2=b2,b1
    return ('T',a1,a2,b1,b2)
def C(n,b1,b2):
    if b1>b2: b1,b2=b2,b1
    if b1>=0 and b2>=0 and (b1==0 or b2==0): return None   # scaleless contact bubble
    return ('C',n,b1,b2)
def add(eq,key,c):
    if key is None: return
    eq[key]=eq.get(key,0)+c
def timeIBP(a1,a2,b1,b2,which):
    e={}
    if which==1:
        add(e,T(a1-1,a2,b1,b2),-(a1+rho1)); add(e,T(a1,a2,b1,b2),k1)
        add(e,T(a1,a2,b1-1,b2),-s); add(e,T(a1,a2,b1,b2-1),-s); add(e,C(a1+a2,b1,b2),s)
    else:
        add(e,T(a1,a2-1,b1,b2),-(a2+rho2)); add(e,T(a1,a2,b1,b2),k2)
        add(e,T(a1,a2,b1-1,b2),s); add(e,T(a1,a2,b1,b2-1),s); add(e,C(a1+a2,b1,b2),-s)
    return e
def momIBP(a1,a2,b1,b2,which):
    e={}
    if which==1:
        for (da,sg) in [((1,0),1),((0,1),-1)]:
            A1,A2=a1+da[0],a2+da[1]
            add(e,T(A1,A2,b1-1,b2),s*sg); add(e,T(A1,A2,b1-2,b2+1),s*sg*sp.Rational(1,2))
            add(e,T(A1,A2,b1,b2-1),s*sg*sp.Rational(1,2)); add(e,T(A1,A2,b1,b2+1),-s*sg*ks2/2)
        add(e,T(a1,a2,b1-2,b2+2),-sp.Rational(b2,2)); add(e,T(a1,a2,b1,b2),d-b1-sp.Rational(b2,2))
        add(e,T(a1,a2,b1,b2+2),sp.Rational(b2,2)*ks2)
    else:
        for (da,sg) in [((1,0),1),((0,1),-1)]:
            A1,A2=a1+da[0],a2+da[1]
            add(e,T(A1,A2,b1-1,b2),s*sg*sp.Rational(1,2)); add(e,T(A1,A2,b1+1,b2-2),s*sg*sp.Rational(1,2))
            add(e,T(A1,A2,b1+1,b2),-s*sg*ks2/2); add(e,T(A1,A2,b1,b2-1),s*sg)
        add(e,T(a1,a2,b1,b2),d-b2-sp.Rational(b1,2)); add(e,T(a1,a2,b1+2,b2-2),-sp.Rational(b1,2))
        add(e,T(a1,a2,b1+2,b2),sp.Rational(b1,2)*ks2)
    return e
def CtimeIBP(n,b1,b2):
    e={}; add(e,C(n-1,b1,b2),-(n+rho1+rho2)); add(e,C(n,b1,b2),k1+k2); return e
def CmomIBP(n,b1,b2,which):
    e={}
    if which==1:
        add(e,C(n,b1-2,b2+2),-sp.Rational(b2,2)); add(e,C(n,b1,b2),d-b1-sp.Rational(b2,2)); add(e,C(n,b1,b2+2),sp.Rational(b2,2)*ks2)
    else:
        add(e,C(n,b1,b2),d-b2-sp.Rational(b1,2)); add(e,C(n,b1+2,b2-2),-sp.Rational(b1,2)); add(e,C(n,b1+2,b2),sp.Rational(b1,2)*ks2)
    return e
def clean(e):
    return {k:sp.factor(sp.expand(v)) for k,v in e.items() if sp.expand(v)!=0}
def sortkey(k):
    if k[0]=='C':
        n,b1,b2=k[1:]; return (0,abs(n)+abs(b1)+abs(b2),int(b1<0 or b2<0),abs(n),abs(b1)+abs(b2),abs(b1),abs(b2),n,b1,b2)
    a1,a2,b1,b2=k[1:]
    return (1,abs(a1)+abs(a2)+abs(b1)+abs(b2),int(b1<0 or b2<0),abs(a1)+abs(a2),abs(b1)+abs(b2),abs(a1),abs(a2),abs(b1),abs(b2),a1,a2,b1,b2)
def build(outdir,arange,brange,nrange,targets):
    eqs=[]
    for a1 in arange:
        for a2 in arange:
            for b1 in brange:
                for b2 in brange:
                    if b1>b2: continue   # symmetric seeds suffice after canonicalisation? keep all for safety below
    for a1,a2,b1,b2 in itertools.product(arange,arange,brange,brange):
        for f in (lambda:timeIBP(a1,a2,b1,b2,1),lambda:timeIBP(a1,a2,b1,b2,2),lambda:momIBP(a1,a2,b1,b2,1),lambda:momIBP(a1,a2,b1,b2,2)):
            e=clean(f());
            if e: eqs.append(e)
    for n,b1,b2 in itertools.product(nrange,brange,brange):
        if C(n,b1,b2) is None: continue
        for f in (lambda:CtimeIBP(n,b1,b2),lambda:CmomIBP(n,b1,b2,1),lambda:CmomIBP(n,b1,b2,2)):
            e=clean(f())
            if e: eqs.append(e)
    # dedupe
    seen=set(); E=[]
    for e in eqs:
        key=tuple(sorted((k,str(v)) for k,v in e.items()))
        if key not in seen: seen.add(key); E.append(e)
    ints=set(targets)
    for e in E: ints.update(e.keys())
    ints=sorted(ints,key=sortkey)
    num={k:i+1 for i,k in enumerate(ints)}
    os.makedirs(outdir+'/userSystem',exist_ok=True)
    with open(outdir+'/userSystem/ibp.kira','w') as f:
        for e in E:
            for k,v in e.items():
                f.write(f"{num[k]}*({str(v).replace('**','^').replace(' ','')})\n")
            f.write("\n")
    with open(outdir+'/list','w') as f:
        for t in sorted(num[t] for t in targets): f.write(f"{t}\n")
    json.dump({str(num[k]):list(k) for k in ints},open(outdir+'/intmap.json','w'))
    open(outdir+'/jobs.yaml','w').write("""jobs:
  - reduce_user_defined_system:
      input_system: {files: ["userSystem"], config: false}
      select_integrals:
        select_mandatory_list:
          - [list]
      run_initiate: true
      run_firefly: true
  - kira2math:
      target:
       - [list]
""")
    print(outdir,'equations',len(E),'integrals',len(ints),'targets',len(targets))
if __name__=='__main__':
    tg=set()
    # massless phi3 targets
    for a1,a2,b1,b2 in itertools.product(range(-4,0),range(-4,0),range(1,4),range(1,4)): tg.add(T(a1,a2,b1,b2))
    # paper basis integrals (compare.py): contact C[0;b], top
    for k in [C(0,1,1),C(0,1,2),C(0,2,2),T(0,-1,1,2),T(-1,0,1,2),T(-1,-1,1,3),T(0,-1,1,1),T(-1,0,1,1),T(-1,-1,0,3),T(-1,-1,1,2),T(-1,-1,2,2)]: tg.add(k)
    build(sys.argv[1],range(-6,3),range(-3,6),range(-12,4),sorted(tg,key=sortkey))
