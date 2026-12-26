"""v0.2, 2026-12-26. Finite checks for Sections 3 and 5 only. Python 3 + SymPy."""
import sympy as s

a, B, u, v, w = s.symbols('a B u v w')
for d in range(1, 13):
    # C is the formal reciprocal of H modulo a^d.
    H = s.Integer(1) + sum((-2)**i * (i+1) * a**i for i in range(1,d))
    C = s.series(1/H, a, 0, d).removeO()
    D, rem = s.div(1-H*C, a**d, a)
    assert rem == 0
    M = s.Matrix([[1,0,0],[0,H,-D],[-B,a**d,C]])
    F = s.Matrix([a**d,B,0])
    G = s.Matrix([a**d,B*H,0])
    assert s.expand(M.det()) == 1 and (M*F-G).expand().is_zero_matrix
    assert s.expand(G.dot(M.cofactor_matrix()*s.Matrix([u,v,w]))-a**d*u-B*v) == 0
    # Pairing on C[a]/(a^d) in the basis a^i, density C(0)=1.
    T = s.Matrix(d,d,lambda i,j: s.expand(C*a**(i+j)).coeff(a,d-1))
    assert T.det() == (-1)**(d*(d-1)//2)

s1, t1 = s.symbols('s t')
assert s.series(1/(1+s1*a+t1*a*a),a,0,3).removeO().expand() == (1-s1*a+(s1**2-t1)*a**2).expand()
print("OK: cylinder and period pairings d=1..12, symbolic cubic example")


# The non-curvilinear algebra C[a,b]/(a^3,b^3) and its socle pairing.
b = s.symbols("b")
basis = [a**i * b**j for i in range(3) for j in range(3)]
def reduce9(poly):
    return sum(c*a**i*b**j for (i,j),c in s.Poly(poly,a,b).terms()
               if i < 3 and j < 3)
unit = 1 + sum((k+1)*e for k,e in enumerate(basis[1:]))
inverse = sum((1-unit)**k for k in range(5))
inverse = reduce9(inverse)
assert reduce9(unit*inverse) == 1
def period9(poly):
    return s.Poly(poly,a,b).coeff_monomial(a**2*b**2)
pair = s.Matrix([[period9(u*v*inverse) for u in basis] for v in basis])
assert pair.det() == 1
assert s.Matrix([a**3,b**3]).jacobian([a,b]).det() == 9*a**2*b**2
for e in basis:
    assert period9(e*unit*inverse) == period9(e)
# Moving basis for the unimodular quotient and the weighted deformation.
c = s.symbols("c")
assert s.Matrix([[-b**3,1,0],[a**3,0,1],[c,0,0]]).det() == c
for i in range(1,7):
    for j in range(1,7):
        L, rem = s.div((c-b**j)**i-(-1)**i*b**(i*j), c, c)
        assert rem == 0
        assert s.expand((c-b**j)**i*u+c*v-((-1)**i*b**(i*j)*u+c*(v+L*u))) == 0
# An explicit basepoint-free pencil and the length of its Artin algebra.
for t in [-2,0,1,3]:
    I = s.groebner([a**3+t*a*b**2,b**3],a,b,order="lex")
    assert [p.LM(order=I.order).exponents for p in I.polys] == [(3,0),(0,3)]
print("OK: length-nine pairing, determinant, powers i,j=1..6, cubic pencils")
