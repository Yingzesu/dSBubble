import sympy as sp, itertools, re
from fractions import Fraction
u,v=sp.symbols('u v'); E1,E2=sp.symbols('E1 E2')
LET=[sp.Integer(2),E1,E2,E1-1,E1+1,E2-1,E2+1,E1+E2,E1-E2]
LNAME=['2','E1','E2','E1-1','E1+1','E2-1','E2+1','E1+E2','E1-E2']
sub={u:E2/E1,v:1/E2}
_fc={}
def fac(expr):
    """exponent vector of a nonzero rational function (in u,v or E) over the alphabet; drops sign"""
    key=sp.srepr(expr)
    if key in _fc: return _fc[key]
    x=sp.factor(sp.together(sp.sympify(expr).subs(sub)))
    vec=[0]*len(LET)
    num,den=sp.fraction(x)
    for part,sg in ((num,1),(den,-1)):
        c,fl=sp.factor_list(part)
        c=abs(sp.Rational(c))
        for pr,mult in sp.factorint(c.p).items():
            if pr!=2: raise ValueError('prime %d in %s'%(pr,expr))
            vec[0]+=sg*mult
        for pr,mult in sp.factorint(c.q).items():
            if pr!=2: raise ValueError('prime %d in %s'%(pr,expr))
            vec[0]-=sg*mult
        for f,m in fl:
            f=sp.expand(f); hit=None
            for i,L in enumerate(LET[1:],1):
                q=sp.cancel(f/L)
                if q.is_number: hit=i; break
            if hit is None: raise ValueError('letter %s'%f)
            vec[hit]+=sg*m
    _fc[key]=tuple(vec); return _fc[key]
def tens(entries):
    """symbol of a single tensor entries[0] x ... x entries[k-1] (each an exponent vector)"""
    out={}
    for idx in itertools.product(*[[ (i,e) for i,e in enumerate(vec) if e] for vec in entries]):
        key=tuple(i for i,_ in idx); c=1
        for _,e in idx: c*=e
        out[key]=out.get(key,0)+c
    return {k:c for k,c in out.items() if c}
def add(a,b,s=1):
    o=dict(a)
    for k,c in b.items():
        o[k]=o.get(k,0)+s*c
        if o[k]==0: del o[k]
    return o
def scal(a,s): return {k:c*s for k,c in a.items()} if s else {}
def shuffle_words(a,b):
    if not a: return [b]
    if not b: return [a]
    return [(a[0],)+w for w in shuffle_words(a[1:],b)]+[(b[0],)+w for w in shuffle_words(a,b[1:])]
def smul(a,b):
    o={}
    for ka,ca in a.items():
        for kb,cb in b.items():
            for w in shuffle_words(ka,kb):
                o[w]=o.get(w,0)+ca*cb
    return {k:c for k,c in o.items() if c}
_gs={}
def symG(w,z):
    """symbol of G(w;z), letters sympy exprs in u,v"""
    key=(tuple(sp.srepr(a) for a in w),sp.srepr(z))
    if key in _gs: return _gs[key]
    if len(w)==0: return {():1}
    a=[z]+list(w)+[0]; out={}
    for i in range(1,len(w)+1):
        n=sp.together(a[i-1]-a[i]); dd=sp.together(a[i+1]-a[i])
        entry=(n if n!=0 else 1)/(dd if dd!=0 else 1)
        if sp.simplify(entry)==1 or sp.simplify(entry)==-1: continue
        ev=fac(entry)
        if not any(ev): continue
        rest=symG(w[:i-1]+w[i:],z)
        for k,c in rest.items():
            for j,e in enumerate(ev):
                if e:
                    kk=k+(j,); out[kk]=out.get(kk,0)+c*e
    out={k:c for k,c in out.items() if c}
    _gs[key]=out; return out
def rho(s):
    """Duhr-Gangl-Rhodes projector killing shuffles"""
    o={}
    for k,c in s.items():
        for kk,cc in rho_word(k).items():
            o[kk]=o.get(kk,0)+c*cc
    return {k:c for k,c in o.items() if c}
_rw={}
def rho_word(k):
    if k in _rw: return _rw[k]
    n=len(k)
    if n==1: return {k:Fraction(1)}
    o={}
    for kk,c in rho_word(k[:-1]).items():
        o[kk+(k[-1],)]=o.get(kk+(k[-1],),0)+Fraction(n-1,n)*c
    for kk,c in rho_word(k[1:]).items():
        o[kk+(k[0],)]=o.get(kk+(k[0],),0)-Fraction(n-1,n)*c
    _rw[k]={a:b for a,b in o.items() if b}; return _rw[k]
def parse_gpl(s):
    m=re.match(r'GPL\[\{(.*)\}, ([uv])\]',s)
    w=[sp.sympify(x.replace('^','**')) for x in m.group(1).split(',')] if m.group(1).strip() else []
    return w,sp.Symbol(m.group(2))
