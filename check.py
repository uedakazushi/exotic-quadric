"""v0.1, 2026-12-26. Finite checks for Section 5 only. Python 3 + SymPy."""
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

