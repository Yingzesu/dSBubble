import pickle,sympy as sp,sys; sys.path.insert(0,'.')
from sym import LET,LNAME,E1,E2
import mpmath as mp; mp.mp.dps=40
terms,gens,X3,Y2=pickle.load(open('classical_S0.pkl','rb'))
if '--classical' not in sys.argv:
    A,B=pickle.load(open('AB.pkl','rb'))
d=sp.Symbol('delta'); sw={E1:E2,E2:E1}
rep={}
for g in gens:
    s=str(g)
    if s.startswith('Li3_'): rep[g]=sp.polylog(3,X3[int(s[4:])])
    elif s.startswith('Li2_'): rep[g]=sp.polylog(2,Y2[int(s[4:])])
    elif s=='PI2': rep[g]=sp.pi**2
    elif s=='Z3': rep[g]=sp.zeta(3)
    else:
        n=s[2:].replace('p','+').replace('m','-'); rep[g]=sp.log(LET[LNAME.index(n)])
if "--classical" not in sys.argv:
    Aexpr=sum(c*mo.subs(rep) for mo,c in A); Bexpr=sum(c*mo.subs(rep) for mo,c in B)
Sexpr=sum(c*sp.Mul(*[g**k for g,k in zip(gens,m)]).subs(rep) for m,c in terms)
if "--classical" in sys.argv:
    pieces = [(sp.Mul(*[g**power for g,power in zip(gens,m)]).subs(rep), c) for m,c in terms]
    with open('../massless_phi3_eps0_classical.m', 'w') as output:
        output.write('S0classical = ' + ' +\n'.join(
            '(' + sp.mathematica_code(c) + ')*(' + sp.mathematica_code(monomial) + ')'
            for monomial,c in pieces) + ';\n')
    sys.exit(0)
Asw=Aexpr.subs(sw,simultaneous=True)
for P in [(sp.Rational(41,10),sp.Rational(13,4)),(sp.Rational(33),sp.Rational(2)),(sp.Rational(7,3),sp.Rational(11,10))]:
    s={E1:P[0],E2:P[1],d:sp.Rational(-5,7)}
    a=sp.N((Aexpr+Asw+Bexpr).subs(s),35); b=sp.N(Sexpr.subs(s),35)
    assert abs(complex(a-b)) < 1e-28
    print(P,a,b,sp.N(a-b,5), 'imag', sp.N(sp.im(a),5))
def mm(e): return sp.mathematica_code(e)
def block(L):
    return ' +\n  '.join('('+mm(sp.factor(c))+')*('+mm(mo.subs(rep))+')' for mo,c in L)
txt=('(* Massless phi3 bubble, S at order ep^0, p=1, valid for E1>E2>1:  S0 = A[E1,E2] + A[E2,E1] + B[E1,E2].\n'
     '   A: %d terms, all functions real for both orderings; B: %d terms (functions of E2/E1-type ratios, Log[E1-E2], and E1<->E2 self-symmetric pieces).\n'
     '   Checked against the GPL form (massless_phi3_eps0_result.m) numerically. *)\n'%(len(A),len(B)))
txt+='Aterm[E1_,E2_] := \n  '+block(A)+';\n\nBterm = \n  '+block(B)+';\n\nS0sym = Aterm[E1,E2] + Aterm[E2,E1] + Bterm;\n'
open('../massless_phi3_eps0_symmetric.m','w').write(txt)
print(len(txt))
