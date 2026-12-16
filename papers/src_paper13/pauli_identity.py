"""Verify the Pauli identity (sigma.pi)^2 = pi^2 - e sigma.B, pi = p - eA, p = -i grad (hbar=1),
on a GENERIC 2-component spinor test function, with a concrete non-trivial gauge.
This is the identity that turns a spinor kinetic term (sigma.pi)^2/2m into pi^2/2m - (e/2m) sigma.B,
i.e. a Zeeman term with g=2. We check it symbolically, not by hand.
"""
import sympy as sp
x,y,z,e=sp.symbols('x y z e',real=True)
# generic vector potential A(x,y,z) -> generic B = curl A (keeps the check gauge-generic)
Ax=sp.Function('Ax')(x,y,z); Ay=sp.Function('Ay')(x,y,z); Az=sp.Function('Az')(x,y,z)
A=[Ax,Ay,Az]
# B = curl A
B=[sp.diff(Az,y)-sp.diff(Ay,z), sp.diff(Ax,z)-sp.diff(Az,x), sp.diff(Ay,x)-sp.diff(Ax,y)]
# Pauli matrices
I=sp.I
s=[sp.Matrix([[0,1],[1,0]]), sp.Matrix([[0,-I],[I,0]]), sp.Matrix([[1,0],[0,-1]])]
Id=sp.eye(2)
# generic spinor test function
u=sp.Function('u')(x,y,z); w=sp.Function('w')(x,y,z)
psi=sp.Matrix([u,w])
coords=[x,y,z]
def pi_op(k,v):            # (p_k - e A_k) acting on 2-spinor v
    return -I*sp.diff(v,coords[k]) - e*A[k]*v
def sigpi(v):              # (sigma . pi) v
    out=sp.zeros(2,1)
    for k in range(3):
        out+= s[k]*pi_op(k,v)
    return out
lhs=sigpi(sigpi(psi))                                   # (sigma.pi)^2 psi
pi2=sp.zeros(2,1)
for k in range(3):
    pi2+= pi_op(k,pi_op(k,psi))                         # pi^2 psi  (component-wise, Id)
sigB=sp.zeros(2,2)
for k in range(3):
    sigB+= s[k]*B[k]
rhs=pi2 - e*sigB*psi                                    # (pi^2 - e sigma.B) psi
diff=sp.simplify(sp.expand(lhs-rhs))
print("(sigma.pi)^2 psi - [pi^2 - e sigma.B] psi  =", diff.T)
print("IDENTITY HOLDS" if diff==sp.zeros(2,1) else "IDENTITY FAILS")
