import mpmath as mp, sympy as sp
from math import comb
s_=sp.Symbol('s')
_cache={}
def decompose(p,q):
    """(s+r)^p (s-r)^q = sum poly[k] r^k + sum plus[j] (s+r)^-j + sum minus[j] (s-r)^-j ; coefficients sympy in s"""
    r=sp.Symbol('r')
    def add(d,k,v): d[k]=sp.simplify(d.get(k,0)+v)
    poly,plus,minus={}, {}, {}
    if p>=0 and q>=0:
        e=sp.Poly(sp.expand((s_+r)**p*(s_-r)**q),r)
        for (k,),c in e.terms(): add(poly,k,c)
    elif p<0 and q<0:
        for P,Q in [(p+1,q),(p,q+1)]:
            a,b,c=decompose(P,Q)
            for k,v in a.items(): add(poly,k,v/(2*s_))
            for k,v in b.items(): add(plus,k,v/(2*s_))
            for k,v in c.items(): add(minus,k,v/(2*s_))
    elif p<0:  # q>=0: (s-r)=2s-(s+r)
        for k in range(q+1):
            c=comb(q,k)*(2*s_)**(q-k)*(-1)**k
            n=p+k
            if n<0: add(plus,-n,c)
            else:
                e=sp.Poly(sp.expand((s_+r)**n),r)
                for (kk,),cc in e.terms(): add(poly,kk,c*cc)
    else:      # p>=0,q<0: (s+r)=2s-(s-r)
        for k in range(p+1):
            c=comb(p,k)*(2*s_)**(p-k)*(-1)**k
            n=q+k
            if n<0: add(minus,-n,c)
            else:
                e=sp.Poly(sp.expand((s_-r)**n),r)
                for (kk,),cc in e.terms(): add(poly,kk,c*cc)
    return poly,plus,minus
def Gparts(b1,b2):
    if (b1,b2) not in _cache:
        a,b,c=decompose(1-b1,1-b2)
        L=lambda dct:{k:sp.lambdify(s_,v,'mpmath') for k,v in dct.items() if v!=0}
        _cache[(b1,b2)]=(L(a),L(b),L(c))
    return _cache[(b1,b2)]
def F21_near1(a,b,c,z,omz):
    # 2F1(a,b;c;z) using exact 1-z (omz) ; requires c-a-b non-integer
    if omz>0.5: return mp.hyp2f1(a,b,c,z)
    g=mp.gamma
    t1=g(c)*g(c-a-b)/(g(c-a)*g(c-b))*mp.hyp2f1(a,b,a+b-c+1,omz)
    t2=g(c)*g(a+b-c)/(g(a)*g(b))*omz**(c-a-b)*mp.hyp2f1(c-a,c-b,c-a-b+1,omz)
    return t1+t2
def G(s,b1,b2,eps,w=None):
    if w is None: w=s-1
    extra=0
    if w<mp.mpf('0.1'): extra=int(-3*mp.log10(w))+10
    with mp.extradps(extra):
        return +G0(s,b1,b2,eps,w)
def G0(s,b1,b2,eps,w):
    poly,plus,minus=Gparts(b1,b2)
    tot=mp.mpf(0)
    for k,c in poly.items():
        if k%2==0: tot+=c(s)*mp.beta(mp.mpf(k+1)/2,1-eps)
    Bf=2**(1-2*eps)*mp.beta(1-eps,1-eps)
    for j,c in list(plus.items())+list(minus.items()):
        tot+=c(s)*Bf*(s+1)**(-j)*F21_near1(j,1-eps,2-2*eps,2/(s+1),w/(s+1))
    return mp.mpf(2)**(b1+b2-2)*tot
def Nd(eps,dl):
    dd=3-2*eps
    return 2**(4-dd)*mp.e**((1+2*dl)*mp.euler*eps)/mp.gamma((dd-1)/2)
def qpow(g,L,p=8):
    # int_0^L g(w) dw with w=L t^p (smooths algebraic endpoint singularity at 0)
    h=lambda t: g(L*t**p)*L*p*t**(p-1)
    return mp.quad(h,[0,1],error=True,maxdegree=12)
def integrate(f,breaks,verbose=False,fw=None):
    # sanitize breakpoints: sorted, unique, starting at 1, second point 2
    bs=sorted(set([mp.mpf(1),mp.mpf(2)]+[mp.mpf(b) for b in breaks if b>2]))
    breaks=bs
    tot=0; errs=[]
    v,e=qpow(fw,breaks[1]-1); tot+=v; errs.append(e)
    for a,b in zip(breaks[1:-1],breaks[2:]):
        v,e=mp.quad(f,[a,b],error=True,maxdegree=12); tot+=v; errs.append(e)
    S=breaks[-1]
    v,e=qpow(lambda w: f(1/w)/w**2,1/S); tot+=v; errs.append(e)
    if verbose: print('   err', [mp.nstr(x,2) for x in errs])
    return tot, max(errs)
def T(a1,a2,b1,b2,k1,k2,eps,rho,verbose=False):
    eps=mp.mpf(eps); rho=mp.mpf(rho); dl=rho/eps
    al=a1+rho; be=a2+rho; nu=al+be+2
    def H(s):
        A=k2+s; B=k1-s
        return A**(-nu)/(al+1)*F21_near1(nu,al+1,al+2,-B/A,(k1+k2)/A)
    f=lambda s: (s*s-1)**(-eps)*G(s,b1,b2,eps)*H(s)/2
    fw=lambda w: (w*(2+w))**(-eps)*G(1+w,b1,b2,eps,w)*H(1+w)/2
    Z,err=integrate(f,[mp.mpf(1),mp.mpf(2),k2,k1,4*k1],verbose,fw)
    return -mp.exp(-1j*mp.pi*rho)*mp.gamma(nu)*Nd(eps,dl)*Z, err
def bubble(b1,b2,eps,dl,verbose=False):
    eps=mp.mpf(eps)
    f=lambda s: (s*s-1)**(-eps)*G(s,b1,b2,eps)/2
    fw=lambda w: (w*(2+w))**(-eps)*G(1+w,b1,b2,eps,w)/2
    Z,err=integrate(f,[mp.mpf(1),mp.mpf(2),mp.mpf(10)],verbose,fw)
    return Nd(eps,dl)*Z
