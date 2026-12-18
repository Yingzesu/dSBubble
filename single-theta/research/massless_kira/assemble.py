# Massless phi3 bubble (nu=3/2 scheme, vertex weight (-tau)^{-4+rho}): SK sum in terms of the paper's canonical bases.
import sympy as sp, itertools
ep,dl,k1,k2=sp.symbols('ep dl k1 k2'); rho=dl*ep
x1,x2,z1,z2,E1,E2=sp.symbols('x1 x2 z1 z2 E1 E2')
def canonT(a1,a2,b1,b2): return ('T',a1,a2,min(b1,b2),max(b1,b2))
def canonM(n1,n2,b1,b2): return ('M',n1,n2,min(b1,b2),max(b1,b2))
# (++), tau1>tau2, external E1 at tau1 ; x_i = -i tau_i
Ppp=sp.expand((1+E1*x1)*(1+E2*x2)*(1-z1*x1)*(1+z1*x2)*(1-z2*x1)*(1+z2*x2))
Y={}
for term in Ppp.as_ordered_terms():
    pw=sp.Poly(term,x1,x2,z1,z2,E1,E2); (m1,m2,n1,n2,e1,e2),c=pw.terms()[0]
    k=canonT(-4+m1,-4+m2,3-n1,3-n2); Y[k]=Y.get(k,0)+c*E1**e1*E2**e2
# (+-)
Ppm=sp.expand((1+E1*x1)*(1+z1*x1)*(1+z2*x1)*(1+E2*x2)*(1+z1*x2)*(1+z2*x2))
X={}
for term in Ppm.as_ordered_terms():
    pw=sp.Poly(term,x1,x2,z1,z2,E1,E2); (m1,m2,n1,n2,e1,e2),c=pw.terms()[0]
    k=canonM(-3+m1,-3+m2,3-n1,3-n2); X[k]=X.get(k,0)+c*E1**e1*E2**e2*sp.gamma(-3+m1+rho)*sp.gamma(-3+m2+rho)
print('(++) integrals',len(Y),' (+-) integrals',len(X))
# paper canonical bases, p=1 (compare.py / eq. pm-sparse-dimension-shifted-periods)
kt=k1+k2
T=lambda *a: ('T',)+a; C=lambda *a:('C',)+a; M=lambda *a:('M',)+a
def lin(d,c=1): return {k:c*v for k,v in d.items()}
fpp_def=[{C(0,1,1):(1-2*ep)**2*kt/ep**2},{C(0,1,2):(4*ep-1)*kt/ep},{C(0,2,2):kt},
 {T(0,-1,1,2):dl**2*ep,T(-1,0,1,2):-dl**2*ep,T(-1,-1,1,3):-dl**2*ep},
 {T(0,-1,1,1):2*dl*(2*ep-1)},{T(-1,0,1,1):2*dl*(2*ep-1)},{T(0,-1,1,2):-dl*ep},{T(-1,0,1,2):dl*ep},
 {T(-1,-1,0,3):-dl**2*ep,T(-1,-1,1,2):dl**2*ep*(4*ep-1)},{T(-1,-1,2,2):dl**2*ep**2}]
fpm_def=[{M(0,0,1,3):-1/ep,M(1,0,1,2):-dl,M(0,1,1,2):-dl},{M(1,0,1,1):-2*(2*ep-1)/ep},{M(0,1,1,1):2*(2*ep-1)/ep},
 {M(1,0,1,2):1},{M(0,1,1,2):1},{M(0,0,0,3):-1/ep,M(0,0,1,2):(4*ep-1)/ep},{M(0,0,2,2):1}]
