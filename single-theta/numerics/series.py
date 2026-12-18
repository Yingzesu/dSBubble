# High-precision two-variable Frobenius solution from the paper's boundary vector, python-flint (arb)
import sympy as sp, mpmath as mp
from flint import acb, acb_mat, arb, ctx
from matrices import *
def bvec_mp(eps,dl):
    eps=mp.mpf(eps); dl=mp.mpf(dl); dd=3-2*eps; g=mp.gamma
    def Bb(b1,b2):
        D=dd
        return mp.sqrt(mp.pi)*mp.e**((1+2*dl)*mp.euler*eps)*g((b1+b2-D)/2)*g((D-b1)/2)*g((D-b2)/2)/(g(mp.mpf(b1)/2)*g(mp.mpf(b2)/2)*g(D-mp.mpf(b1+b2)/2))
    ph=mp.exp(-1j*mp.pi*dl*eps)
    n1=-ph*g(1+2*dl*eps)*(1-2*eps)**2/eps**2*Bb(1,1)
    n2=-ph*g(1+2*dl*eps)*(4*eps-1)/eps*Bb(1,2)
    n3=-ph*g(1+2*dl*eps)*Bb(2,2)
    pref=2**(2*eps)*2*mp.sqrt(mp.pi)*mp.e**((1+2*dl)*mp.euler*eps)/g(dd/2)*ph
    c12=dl**2*eps*ph*g(dl*eps)**2*Bb(1,3)
    c14=dl*pref*g(dl*eps)*g((dl+2)*eps)*g(2-2*eps)
    c44=dl**2/(dl+2)*pref*g(2-2*eps)*g(2*(1+dl)*eps)*g(2*eps)*g(1-(dl+2)*eps)/g(1-dl*eps)
    d12=dl**2*eps*(1-4*eps)*ph*g(dl*eps)**2*Bb(1,2)
    b4=-dl**2*eps**2*ph*g(dl*eps)**2*Bb(2,2)
    return [n1,n2,n3,c12+n1/2,(dl+2)*c44/dl,c14+c44,mp.mpc(0),mp.mpc(0),d12-n2/2-dl*c14+2*c44,b4-n3/2]
def toacb(z):
    z=mp.mpc(z); return acb(arb(mp.nstr(z.real,mp.mp.dps,strip_zeros=False)),arb(mp.nstr(z.imag,mp.mp.dps,strip_zeros=False)))
def ratm(M):
    return acb_mat([[acb(arb(str(sp.Rational(x)))) if True else 0 for x in M.row(i)] for i in range(M.rows)])
def solve(eps,dl,u,v,N,prec_bits=320):
    """eps,dl sympy Rationals; u,v sympy Rationals. returns list of 10 acb values of f"""
    ctx.prec=prec_bits
    mp.mp.dps=int(prec_bits*0.30)+10
    R={k:ratm(M_.subs(d,dl)) for k,M_ in dict(u=Ru,v=Rv,muv=R1muv,puv=R1puv,mv=R1mv,pv=R1pv,pu=R1pu).items()}
    b=bvec_mp(mp.mpf(sp.Rational(eps).p)/sp.Rational(eps).q, mp.mpf(sp.Rational(dl).p)/sp.Rational(dl).q)
    bA=acb_mat([[toacb(x)] for x in b])
    # joint eigendecomposition (exact)
    A=(Ru+sp.sqrt(2)*Rv).subs(d,dl)
    P,J=A.jordan_form()
    assert J.is_diagonal()
    Pinv=P.inv()
    Ruu=Ru.subs(d,dl); Rvv=Rv.subs(d,dl)
    modes={}
    for k in range(10):
        col=P[:,k]; i0=[i for i in range(10) if col[i]!=0][0]
        rr=sp.cancel((Ruu*col)[i0]/col[i0]); ss=sp.cancel((Rvv*col)[i0]/col[i0])
        proj=sp.simplify(col*Pinv[k,:])
        modes[(rr,ss)]=modes.get((rr,ss),sp.zeros(10,10))+proj
    epsA=acb(arb(str(sp.Rational(eps)))); I=acb_mat(10,10,[acb(1) if i==j else acb(0) for i in range(10) for j in range(10)])
    uA=acb(arb(str(sp.Rational(u)))); vA=acb(arb(str(sp.Rational(v))))
    total=acb_mat(10,1,[0]*10)
    for (rr,ss),proj in modes.items():
        h00=acb_mat([[acb(arb(str(sp.Rational(x)))) for x in sp.simplify(proj).row(i)] for i in range(10)])*bA
        rA=acb(arb(str(sp.Rational(rr)))); sA=acb(arb(str(sp.Rational(ss))))
        h={}; h[(0,0)]=h00
        zero=acb_mat(10,1,[0]*10)
        # m=0 column via v-equation: (s eps + n - eps Rv) h0n = eps[ -Rmv * sum_{j>=1} h0,n-j + Rpv * sum_{j>=1} (-1)^{j+1} h0,n-j ]
        Ssum=zero; Salt=zero
        for n in range(1,N+1):
            Ssum=Ssum+h[(0,n-1)]; Salt=h[(0,n-1)]-Salt
            rhs=epsA*(R['pv']*Salt-R['mv']*Ssum)
            h[(0,n)]=((sA*epsA+n)*I-epsA*R['v']).solve(rhs)
        Su={};Uu={};Vu={}
        for m in range(1,N+1):
            Mm=((rA*epsA+m)*I-epsA*R['u'])
            for n in range(0,N+1):
                Su[(m,n)]=h[(m-1,n)]-(Su[(m-1,n)] if m>1 else zero)
                if n>=1:
                    Uu[(m,n)]=h[(m-1,n-1)]+(Uu[(m-1,n-1)] if (m>1 and n>1) else zero)
                    Vu[(m,n)]=h[(m-1,n-1)]-(Vu[(m-1,n-1)] if (m>1 and n>1) else zero)
                    rhs=R['pu']*Su[(m,n)]-R['muv']*Uu[(m,n)]+R['puv']*Vu[(m,n)]
                else:
                    rhs=R['pu']*Su[(m,n)]
                h[(m,n)]=Mm.solve(epsA*rhs)
        ser=zero
        upow=[acb(1)]; vpow=[acb(1)]
        for i in range(N): upow.append(upow[-1]*uA); vpow.append(vpow[-1]*vA)
        lastsz=0
        for (m,n),hv in h.items():
            ser=ser+hv*(upow[m]*vpow[n])
        total=total+ser*((uA**(rA*epsA))*(vA**(sA*epsA)))
    return [total[i,0] for i in range(10)], h
if __name__=='__main__':
    import sys,time
    eps=sp.Rational(3,10); dl=sp.Integer(1)
    for N in [40,60,80]:
        t=time.time()
        f,h=solve(eps,dl,sp.Rational(1,3),sp.Rational(1,4),N)
        print(N, time.time()-t)
        for i in [4,9]: print('  f%d'%(i+1), f[i].str(40))
