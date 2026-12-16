"""Count Killing spinors of 5d minimal (gauged) supergravity.

Killing spinors are parallel sections of the supercovariant connection D_mu = nabla_mu + M_mu acting
on Dirac spinors (4 complex = 8 real components). Their number equals the dimension of the joint
kernel of the curvature  R_{mu nu} = [D_mu, D_nu]  and its covariant derivative  D_rho R_{mu nu}  at a
generic point (higher derivatives are checked implicitly by using several random points). We count
real supercharges as 2 x (complex dimension).

Everything is computed from g and A alone: an orthonormal frame from an LDL^T factorisation of g,
then nested high-order finite differences in 100-digit arithmetic. Coordinates on which g and A do
not depend are skipped, which keeps the cost down.

Conventions (signature -,+,+,+,+; gamma matrices with {gamma_a, gamma_b} = 2 eta_ab):

    M_mu = ALPHA (gamma_mu Fslash - 2 F_{mu nu} gamma^nu) + BETA F_{mu nu} gamma^nu
           + KAPPA/ell gamma_mu + LAMBDA/ell A_mu,         Fslash = F_{nu rho} gamma^nu gamma^rho,

with REP the sign of gamma_4 relative to gamma_0 gamma_1 gamma_2 gamma_3, tied to the orientation
sign recorded for each solution. The constants below were fixed by requiring that the known maximally
supersymmetric solutions have flat supercovariant connections (see scripts/calibrate_killing.py).
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 100
I = mp.mpc(0, 1)

def _m(rows):
    return mp.matrix(rows)

def _kron(a, b):
    out = mp.matrix(4, 4)
    for i in range(2):
        for j in range(2):
            for k in range(2):
                for l in range(2):
                    out[2 * i + k, 2 * j + l] = a[i, j] * b[k, l]
    return out

S1 = _m([[0, 1], [1, 0]]); S2 = _m([[0, -I], [I, 0]]); S3 = _m([[1, 0], [0, -1]]); E2 = mp.eye(2)
ETA = [-1, 1, 1, 1, 1]

def gammas(rep):
    """Frame gamma matrices gamma_a (lower index), a = 0..4."""
    return [I * _kron(S1, E2), _kron(S2, S1), _kron(S2, S2), _kron(S2, S3), rep * _kron(S3, E2)]

# Coefficients of the supercovariant connection, fixed by calibration (scripts/calibrate_killing.py):
# AdS2 x S3 flat => ALPHA = +-i/(4 sqrt3), BETA = -4 ALPHA; NH-BMPV and Goedel flat => REP = -sigma;
# AdS5 flat => KAPPA = +-1/2; Gutowski-Reall with exactly 2 supercharges => LAMBDA = -2 sqrt3 i KAPPA.
CONV = {'ALPHA': I / (4 * mp.sqrt(3)), 'BETA': -I / mp.sqrt(3), 'KAPPA': mp.mpf(1) / 2, 'LAMBDA': -I * mp.sqrt(3)}

def rep_for(orientation):
    """Gamma-matrix representation sign for a solution with orientation sign sigma ('either' -> +1)."""
    return -1 if orientation in (1, 'either') else 1

D1 = [(-2, mp.mpf(1) / 12), (-1, mp.mpf(-8) / 12), (1, mp.mpf(8) / 12), (2, mp.mpf(-1) / 12)]
H = [mp.mpf('1e-20'), mp.mpf('1e-12'), mp.mpf('1e-6')]


class Spinors:
    def __init__(self, X, g, A, ell, conv, rep):
        self.X = list(X)
        self.n = 5
        free = set().union(*[sp.sympify(e).free_symbols for e in list(g) + list(A)])
        self.active = [i for i, x in enumerate(self.X) if x in free]
        self.gf = [[sp.lambdify(self.X, g[a, b], 'mpmath') for b in range(5)] for a in range(5)]
        self.Af = [sp.lambdify(self.X, sp.sympify(a), 'mpmath') for a in A]
        self.ell = None if ell is None else mp.mpf(sp.N(ell, 110))
        self.c = {k: (None if v is None else mp.mpmathify(v)) for k, v in conv.items()}
        self.gam = gammas(rep)

    # ---- pointwise geometry -------------------------------------------------
    def metric(self, x):
        return mp.matrix([[mp.mpmathify(self.gf[a][b](*x)) for b in range(5)] for a in range(5)])

    def vielbein(self, x):
        G = self.metric(x)
        if not hasattr(self, '_T'):
            self._T = None
            if min(abs(G[i, i]) for i in range(5)) < mp.mpf('1e-40'):
                # null coordinates: LDL needs non-zero pivots, so use a fixed generic constant basis change
                self._T = mp.matrix([[1 if i == j else mp.mpf(1) / (2 + i + 2 * j) for j in range(5)] for i in range(5)])
        if self._T is not None:
            Eg = self._ldl_frame(self._T.T * G * self._T)
            return Eg * self._T**-1
        return self._ldl_frame(G)

    def _ldl_frame(self, G):
        n = 5; L = mp.eye(n); D = [mp.mpf(0)] * n
        for j in range(n):
            D[j] = G[j, j] - sum(L[j, k]**2 * D[k] for k in range(j))
            for i in range(j + 1, n):
                L[i, j] = (G[i, j] - sum(L[i, k] * L[j, k] * D[k] for k in range(j))) / D[j]
        neg = [k for k in range(n) if D[k] < 0]
        if len(neg) != 1:
            raise ValueError('metric is not Lorentzian at this point')
        order = neg + [k for k in range(n) if k != neg[0]]
        E = mp.matrix(n, n)                          # E[a, mu] = e^a_mu
        for a, k in enumerate(order):
            for mu in range(n):
                E[a, mu] = mp.sqrt(abs(D[k])) * L[mu, k]
        return E

    def deriv(self, fn, x, level):
        """Derivatives d_mu fn(x) for all mu (zero along inactive coordinates)."""
        base = None; out = []
        for mu in range(5):
            if mu not in self.active:
                if base is None:
                    base = fn(x)
                out.append(self._zero_like(base)); continue
            acc = None
            for k, w in D1:
                y = list(x); y[mu] = y[mu] + k * H[level]
                v = self._scale(fn(y), w / H[level])
                acc = v if acc is None else self._add(acc, v)
            out.append(acc)
        return out

    @staticmethod
    def _zero_like(v):
        if isinstance(v, list):
            return [Spinors._zero_like(u) for u in v]
        if isinstance(v, mp.matrix):
            return mp.matrix(v.rows, v.cols)
        return mp.mpf(0)

    @staticmethod
    def _scale(v, s):
        if isinstance(v, list):
            return [Spinors._scale(u, s) for u in v]
        return v * s

    @staticmethod
    def _add(a, b):
        if isinstance(a, list):
            return [Spinors._add(u, w) for u, w in zip(a, b)]
        return a + b

    def christoffel(self, x):
        G = self.metric(x); Gi = G**-1
        dG = self.deriv(self.metric, x, 0)           # dG[c][a, b] = d_c g_ab
        return [[[sum(Gi[a, d] * (dG[b][d, c] + dG[c][d, b] - dG[d][b, c]) for d in range(5)) / 2
                  for c in range(5)] for b in range(5)] for a in range(5)], G, Gi

    def potential(self, x):
        return [mp.mpmathify(f(*x)) for f in self.Af]

    def omega(self, x):
        """Supercovariant connection matrices Omega_mu, mu = 0..4, at x."""
        Gam, G, Gi = self.christoffel(x)
        E = self.vielbein(x); Ei = E**-1               # Ei[mu, a] = e_a^mu
        dE = self.deriv(lambda y: self.vielbein(y)**-1, x, 0)   # d_mu e_a^nu
        dA = self.deriv(self.potential, x, 0)
        A = self.potential(x)
        F = [[dA[m][n] - dA[n][m] for n in range(5)] for m in range(5)]
        gl = [sum((E[a, mu] * self.gam[a] for a in range(5)), mp.matrix(4, 4)) for mu in range(5)]   # gamma_mu
        gu = [sum((Gi[mu, nu] * gl[nu] for nu in range(5)), mp.matrix(4, 4)) for mu in range(5)]    # gamma^mu
        Fs = mp.matrix(4, 4)
        for nu in range(5):
            for rh in range(5):
                if F[nu][rh] != 0:
                    Fs += F[nu][rh] * gu[nu] * gu[rh]
        gup = [ETA[a] * self.gam[a] for a in range(5)]
        out = []
        for mu in range(5):
            # spin connection omega_mu^{ab} = e^a_nu (d_mu e^{b nu} + Gamma^nu_{mu lam} e^{b lam})
            Om = mp.matrix(4, 4)
            for a in range(5):
                for b in range(a + 1, 5):
                    w = sum(E[a, nu] * (dE[mu][nu, b] + sum(Gam[nu][mu][la] * Ei[la, b] for la in range(5)))
                            for nu in range(5)) * ETA[b]
                    Om += w * (self.gam[a] * self.gam[b] - self.gam[b] * self.gam[a]) / 4   # (1/4) omega_mu^{ab} gamma_ab
            Fg = sum((F[mu][nu] * gu[nu] for nu in range(5)), mp.matrix(4, 4))
            Om += self.c['ALPHA'] * (gl[mu] * Fs - 2 * Fg) + self.c['BETA'] * Fg
            if self.ell is not None:
                Om += self.c['KAPPA'] / self.ell * gl[mu] + self.c['LAMBDA'] / self.ell * A[mu] * mp.eye(4)
            out.append(Om)
        return out

    def curvature(self, x):
        Om = self.omega(x)
        dOm = self.deriv(self.omega, x, 1)            # dOm[rho][mu]
        R = {}
        for m in range(5):
            for n in range(m + 1, 5):
                R[(m, n)] = dOm[m][n] - dOm[n][m] + Om[m] * Om[n] - Om[n] * Om[m]
        return R, Om

    def count(self, x, with_derivative=True, tol=mp.mpf('1e-30')):
        """Complex dimension of the joint kernel at x, and singular values used."""
        R, Om = self.curvature(x)
        mats = list(R.values())
        if with_derivative and self._rank(mats, tol)[0] not in (0, 4):
            Gam, _, _ = self.christoffel(x)
            def Rlist(y):
                Ry, _ = self.curvature(y); return [Ry[k] for k in sorted(Ry)]
            dR = self.deriv(Rlist, x, 2)
            keys = sorted(R)
            for r in range(5):
                for i, (m, n) in enumerate(keys):
                    M = dR[r][i] + Om[r] * R[(m, n)] - R[(m, n)] * Om[r]
                    for l in range(5):
                        if Gam[l][r][m] != 0:
                            M -= Gam[l][r][m] * self._Rget(R, l, n)
                        if Gam[l][r][n] != 0:
                            M -= Gam[l][r][n] * self._Rget(R, m, l)
                    mats.append(M)
        return self._rank(mats, tol)

    @staticmethod
    def _Rget(R, a, b):
        if a == b:
            return mp.matrix(4, 4)
        return R[(a, b)] if a < b else -R[(b, a)]

    @staticmethod
    def _rank(mats, tol):
        """(kernel dimension, kernel basis as list of vectors, eigenvalues) of the stacked matrices."""
        N = mp.matrix(4, 4)
        for M in mats:
            N += M.H * M
        ev, Q = mp.eighe(N)
        scale = max(max(abs(e) for e in ev), mp.mpf(1))
        ker = [i for i in range(4) if abs(ev[i]) < tol * scale]
        return len(ker), [Q[:, i] for i in ker], [ev[i] for i in range(4)]


def count_supercharges(mod, orientation, nparam=2, npts=2, seed=11):
    """Real supercharges preserved, from random parameter draws and points (minimum over samples,
    since special points can only enlarge the kernel). Returns (count, smallest gap ratio)."""
    import random
    Rn = random.Random(seed)
    counts = []; gaps = []
    for _ in range(nparam):
        p = {k: gen(Rn) for k, gen in mod.PARAMS.items()}
        X, g, A, ell = mod.build(p)
        S = Spinors(X, g, A, ell, CONV, rep_for(orientation))
        for _ in range(npts):
            pt = [mp.mpmathify(sp.N(mod.COORDS[x](Rn), 110)) for x in X]
            k, _, ev = S.count(pt)
            counts.append(2 * k)
            zero = sorted(abs(e) for e in ev)
            if 0 < k < 4:
                gaps.append(zero[k - 1] / zero[k])
    return min(counts), (max(gaps) if gaps else 0.0)
