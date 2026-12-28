"""Local identities in the classification manuscript, §9. Python 3 + SymPy."""
import sympy as s

def matrix(name):
    return s.Matrix(2, 2, s.symbols(name + "0:4"))

def square_norm(m):
    return s.trace(m * m.H).expand()

def check(expr):
    if s.expand(expr) != 0:
        raise ArithmeticError(expr)

# 9.48. Conjugate paired frames. Det(e,n) = 1, m = n - e*U.
Z, U = matrix("a"), matrix("u")
E = s.eye(2).col_join(Z)
n = s.zeros(2).col_join(s.eye(2))
D = E.row_join(Z.conjugate().col_join(s.eye(2))).det()
check(E.row_join(n-E*U).det()-1)
check(D - (s.eye(2)-Z*Z.conjugate()).det())
check(D-D.conjugate())

# 9.50. The wedge pairing with -f^2 is -2 times the adjugate.
x, y = s.symbols("x y", real=True)
a, b, c = s.symbols("a b c")
f = s.Matrix([[x, a, b], [s.conjugate(a), y, c],
              [s.conjugate(b), s.conjugate(c), -x-y]])
Y = -2*f.adjugate()
check(s.trace(Y)-square_norm(f))
check(s.trace(Y)**2-square_norm(Y))
check(Y[0, 0]+Y[1, 1]-2*((x+y)**2+b*b.conjugate()+c*c.conjugate()))

# Evaluate the mixed components of ddc chi in independent complex variables.
# At the point f=P=0, only the prescribed jets enter. Capital letters
# denote independent conjugates of z and the transverse coordinates.
z, w, u, v, p, q, J = s.symbols("z w u v p q J")
Q, A = matrix("q"), matrix("h")
R = Q*Q.conjugate()
column = Q*s.Matrix([p,q])-w*R*s.Matrix([u,v])
conj = Q.conjugate()*s.Matrix([u,v])-z*R.conjugate()*s.Matrix([p,q])
H = s.eye(2)+z*A+w*A.H+z*w*s.diag(J,0)
M = (-column.T).col_join(s.eye(2))*H*(-conj).row_join(s.eye(2))
origin = {var: 0 for var in (z,w,u,v,p,q)}
def jet(expr, i, j):
    return expr.expand().coeff(i,1).coeff(j,1).subs(origin)

trace_closed = sum(jet(M[i,i],z,w)+jet(M[0,0],r,t)
                   -jet(M[0,i],r,w)-jet(M[i,0],z,t)
                   for i,(r,t) in enumerate(((u,p),(v,q)),1))
check(trace_closed-J+2*s.trace(R)-square_norm(Q))
det = H.det()
delta = jet(det,z,w)-det.expand().coeff(z,1).subs(origin)*det.expand().coeff(w,1).subs(origin)
log_b = (delta.subs(J,J-trace_closed)-s.trace(R))/2
check(log_b+square_norm(Q-Q.T)/4+square_norm(A)/2)

# 9.55. Twice differentiate the volume from the dual matrix of Xi/2.
r, l, m, k = s.symbols("r l m k", real=True)
B = s.diag(l,m,k)
vol = s.sqrt((s.eye(3)+r*B/2).det())
check(vol.diff(r).subs(r,0)-s.trace(B)/4)
check(8*vol.diff(r,2).subs(r,0)-(s.trace(B)**2/2-s.trace(B*B)))
check(vol.diff(r,2).subs({r:0,l:0,m:1,k:-1})+s.Rational(1,4))
check(vol.diff(r,2).subs({r:0,l:0,m:1,k:1}))
print("Verified determinant, curvature cone, mixed leaf jets and volume Hessian.")
