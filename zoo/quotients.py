"""Supercharges that survive a quotient by a U(1) isometry.

If the metric and gauge field do not depend on a coordinate x^k (so the LDL frame used in zoo.killing
does not either), Killing spinors obey  d_k eps = -Omega_k eps  along the orbit, with Omega_k the
supercovariant connection. On the space K of Killing spinor values at a point, -Omega_k acts with
eigenvalues i*lambda; a quotient x^k ~ x^k + Delta keeps exactly the spinors with exp(i lambda Delta) = 1.
(This uses the spin structure inherited from the cover.)
"""
import mpmath as mp
import sympy as sp
from zoo.killing import Spinors, CONV, rep_for

def charges(mod, orientation, coord, params, point):
    X, g, A, ell = mod.build(params)
    S = Spinors(X, g, A, ell, CONV, rep_for(orientation))
    x = [mp.mpmathify(sp.N(c, 110)) for c in point]
    k, basis, ev = S.count(x)
    Om = S.omega(x)[X.index(coord)]
    if k == 0:
        return []
    B = mp.matrix(4, k)
    for j, v in enumerate(basis):
        for i in range(4):
            B[i, j] = v[i]
    # restrict -Omega to K: solve B c' = -Omega B c in least squares (K is invariant)
    T = (B.H * B) ** -1 * B.H * (-Om) * B
    lam = mp.eig(T)[0]
    return [complex(l / 1j) for l in lam]          # lambda values (real for unitary action)

def surviving(lams, delta):
    """Real supercharges surviving x ~ x + delta, given the lambda values (complex dim each)."""
    return 2 * sum(1 for l in lams if abs(mp.exp(1j * l.real * delta) - 1) < 1e-20 and abs(l.imag) < 1e-20)
