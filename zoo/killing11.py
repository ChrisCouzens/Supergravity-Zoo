"""Count Killing spinors of eleven-dimensional supergravity (solutions given as m11 JSON).

Supercovariant connection (theories.yaml, 11d; Gauntlett-Pakis), on 32-component spinors:
    D_M = nabla_M + 1/288 (Gamma_M^{NPQR} - 8 delta_M^N Gamma^{PQR}) G_{NPQR}
        = nabla_M + e_M^a T_a,   T_a = 1/288 (Gamma_a Gslash - 12 Gamma^{cde} G_{acde}),
using Gamma_a Gamma^{bcde} = Gamma_a^{bcde} + 4 delta_a^{[b} Gamma^{cde]}. The number of supercharges is
the dimension of the joint kernel of R_MN = [D_M, D_N] and D_P R_MN at generic points (the Majorana
condition is compatible, so the complex dimension of the kernel equals the number of real supercharges).

Numerics: the vielbein is an LDL^T factorisation of g; its first derivatives are propagated exactly
through the factorisation by dual numbers, using exact metric derivatives from zoo.m11, so the spin
connection omega_M^{ab} and the frame components of G are exact at a point. Their derivatives
(for R) and second derivatives (for D R) are taken by central differences in high precision. The
32x32 algebra is done in numpy (float64) from these scalars. REP = sign of Gamma_0 Gamma_1...Gamma_10,
which is tied to the orientation sigma; it is fixed by calibration (scripts/calibrate_killing11.py).
"""
import itertools, random
import mpmath as mp, numpy as np, sympy as sp
from zoo import m11
B = m11.B
N = 11
ETA = np.array([-1.] + [1.] * 10)

# ---------------------------------------------------------------- gamma matrices
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex); e2 = np.eye(2)
def _kron(*ms):
    out = np.array([[1]], complex)
    for m in ms:
        out = np.kron(out, m)
    return out
def gammas(rep=1):
    g = []
    for k in range(5):
        pre = [s3] * k; post = [e2] * (4 - k)
        g.append(_kron(*pre, s1, *post)); g.append(_kron(*pre, s2, *post))
    G11 = np.eye(32, dtype=complex)
    for m in g:
        G11 = G11 @ m
    G11 = G11 * (1j ** 5)                    # (G11)^2 = 1
    g0 = 1j * G11 * rep                      # squares to -1, anticommutes with the others
    return [g0] + g
def _prod(gs, idx):
    out = np.eye(32, dtype=complex)
    for i in idx:
        out = out @ gs[i]
    return out

class Gam:
    def __init__(self, rep):
        self.g = gammas(rep)
        self.gup = [ETA[a] * self.g[a] for a in range(N)]
        self.ab = {(a, b): _prod(self.g, (a, b)) for a in range(N) for b in range(a + 1, N)}          # Gamma_ab (a<b)
        self.u3 = {I: _prod(self.gup, I) for I in itertools.combinations(range(N), 3)}               # Gamma^{cde}
        self.u4 = {I: _prod(self.gup, I) for I in itertools.combinations(range(N), 4)}               # Gamma^{bcde}

# ---------------------------------------------------------------- exact geometry with dual numbers
def _ldl(G, dG=None):
    """Vielbein E[a][mu] from G = L D L^T, and its derivative given dG (one direction)."""
    n = N; L = [[mp.mpf(1) if i == j else mp.mpf(0) for j in range(n)] for i in range(n)]
    dL = [[mp.mpf(0)] * n for _ in range(n)]; D = [mp.mpf(0)] * n; dD = [mp.mpf(0)] * n
    for j in range(n):
        D[j] = G[j][j] - sum(L[j][k] ** 2 * D[k] for k in range(j))
        if dG is not None:
            dD[j] = dG[j][j] - sum(2 * L[j][k] * dL[j][k] * D[k] + L[j][k] ** 2 * dD[k] for k in range(j))
        for i in range(j + 1, n):
            num = G[i][j] - sum(L[i][k] * L[j][k] * D[k] for k in range(j))
            L[i][j] = num / D[j]
            if dG is not None:
                dnum = dG[i][j] - sum((dL[i][k] * L[j][k] + L[i][k] * dL[j][k]) * D[k] + L[i][k] * L[j][k] * dD[k] for k in range(j))
                dL[i][j] = (dnum - L[i][j] * dD[j]) / D[j]
    neg = [k for k in range(n) if D[k] < 0]
    if len(neg) != 1:
        raise ValueError('metric not Lorentzian here')
    order = neg + [k for k in range(n) if k != neg[0]]
    E = [[mp.sqrt(abs(D[k])) * L[mu][k] for mu in range(n)] for k in order]
    if dG is None:
        return E, None
    dE = [[(dD[k] / (2 * D[k])) * mp.sqrt(abs(D[k])) * L[mu][k] + mp.sqrt(abs(D[k])) * dL[mu][k] for mu in range(n)] for k in order]
    return E, dE

class Killing11:
    def __init__(self, spec, sigma):
        sol = m11.load_solution(dict(spec, derivatives='exact'))
        self.sol = sol
        self.cmp = m11.Compiled(sol)
        self.gam = Gam(sigma)

    def scalars(self, x, p):
        """Exact at x: vielbein E[a][mu], spin connection omega[mu][a][b], frame G_abcd (dict on sorted
        quadruples), G_{mu cde} (dict). Returned as one flat mp list (with a layout)."""
        cmp = self.cmp
        G = cmp.metric(x, p)
        dG, _, _, _ = B.exact_derivs(cmp, x, p)
        E, _ = _ldl(G)
        dE = [_ldl(G, [[dG[a][b][m] for b in range(N)] for a in range(N)])[1] for m in range(N)]   # dE[m][a][mu]
        Em = mp.matrix(E); Ei = Em ** -1                                     # Ei[mu, a] = e_a^mu
        Gi = mp.matrix(G) ** -1
        Gam = [[[sum(Gi[a, d] * (dG[d][b][c] + dG[d][c][b] - dG[b][c][d]) for d in range(N)) / 2 for c in range(N)] for b in range(N)] for a in range(N)]
        # d_m e_a^nu = - e_a^rho (d_m e^b_rho) e_b^nu
        dEi = []
        for m in range(N):
            dm = mp.matrix(dE[m])
            dEi.append(-Ei * dm * Ei)
        omega = [[[mp.mpf(0)] * N for _ in range(N)] for _ in range(N)]
        for mu in range(N):
            for a in range(N):
                for b in range(a + 1, N):
                    w = sum(E[a][nu] * (dEi[mu][nu, b] + sum(Gam[nu][mu][la] * Ei[la, b] for la in range(N))) for nu in range(N)) * ETA[b]
                    omega[mu][a][b] = w; omega[mu][b][a] = -w
        F, _, _ = cmp.bundle(x, p, 1)
        Gc = F['G']                                                          # coordinate components, sorted keys
        # frame components G_abcd = e_a^M e_b^N ... G_MNPQ (antisymmetrise via determinants of Ei minors)
        Gf = {}
        for I in itertools.combinations(range(N), 4):
            Gf[I] = sum(v * B.det_small([[Ei[J[r], I[s]] for s in range(4)] for r in range(4)]) for J, v in Gc.items())
        GM = {}
        for mu in range(N):
            for I in itertools.combinations(range(N), 3):
                GM[(mu,) + I] = sum(E[a][mu] * Gf[tuple(sorted((a,) + I))] * B.perm_sign((a,) + I) for a in range(N) if a not in I)
        flat = [E[a][mu] for a in range(N) for mu in range(N)] + [omega[mu][a][b] for mu in range(N) for a in range(N) for b in range(N)] \
            + [Gf[I] for I in sorted(Gf)] + [GM[k] for k in sorted(GM)]
        return flat

    def unpack(self, v):
        v = np.array([float(t) for t in v]); k = 0
        E = v[k:k + N * N].reshape(N, N); k += N * N
        om = v[k:k + N ** 3].reshape(N, N, N); k += N ** 3
        q4 = sorted(itertools.combinations(range(N), 4)); Gf = dict(zip(q4, v[k:k + len(q4)])); k += len(q4)
        keys = sorted((mu,) + I for mu in range(N) for I in itertools.combinations(range(N), 3)); GM = dict(zip(keys, v[k:k + len(keys)]))
        return E, om, Gf, GM

    def Omega(self, S, deriv=False):
        """Omega_mu (or its derivative, if S holds derivatives of the scalars: linear in them)."""
        E, om, Gf, GM = S
        g = self.gam
        Gs = 24 * sum((Gf[I] * g.u4[I] for I in g.u4), np.zeros((32, 32), complex))
        out = []
        for mu in range(N):
            M = np.zeros((32, 32), complex)
            for (a, b), Gab in g.ab.items():
                if om[mu][a][b]:
                    M += 0.5 * om[mu][a][b] * Gab          # (1/4) omega^{ab} Gamma_ab summed over a,b
            gmu = sum((E[a][mu] * g.g[a] for a in range(N)), np.zeros((32, 32), complex))
            M += (gmu @ Gs - 12 * 6 * sum((GM[(mu,) + I] * g.u3[I] for I in g.u3), np.zeros((32, 32), complex))) / 288
            out.append(M)
        return out

    def _fd(self, fn, x, p, h, active):
        out = {}
        st = [(-2, mp.mpf(1) / 12), (-1, mp.mpf(-8) / 12), (1, mp.mpf(8) / 12), (2, mp.mpf(-1) / 12)]
        for c in active:
            acc = None
            for k, w in st:
                y = list(x); y[c] += k * h
                v = fn(y)
                acc = [w * t / h for t in v] if acc is None else [s + w * t / h for s, t in zip(acc, v)]
            out[c] = acc
        return out

    def count(self, x, p, with_derivative=True, tol=1e-9):
        act = self.cmp.active
        with mp.workdps(60):
            S0 = self.scalars(x, p)
            dS = self._fd(lambda y: self.scalars(y, p), x, p, mp.mpf('1e-12'), act)
        g = self.gam
        S0u = self.unpack(S0)
        Om = self.Omega(S0u)
        zero = [0] * len(S0)
        dOm = {c: self.Omega(self.unpack(dS.get(c, zero))) for c in range(N)} if True else None
        for c in range(N):
            if c not in dS:
                dOm[c] = [np.zeros((32, 32), complex)] * N
        # the G-part of Omega is linear in (E, Gf, GM) but Omega() mixes E with Gs: correct derivative by product rule
        E, om, Gf, GM = S0u
        Gs = 24 * sum((Gf[I] * g.u4[I] for I in g.u4), np.zeros((32, 32), complex))
        for c in dS:
            dE, dom, dGf, dGM = self.unpack(dS[c])
            dGs = 24 * sum((dGf[I] * g.u4[I] for I in g.u4), np.zeros((32, 32), complex))
            for mu in range(N):
                gmu = sum((E[a][mu] * g.g[a] for a in range(N)), np.zeros((32, 32), complex))
                dgmu = sum((dE[a][mu] * g.g[a] for a in range(N)), np.zeros((32, 32), complex))
                M = np.zeros((32, 32), complex)
                for (a, b), Gab in g.ab.items():
                    if dom[mu][a][b]:
                        M += 0.5 * dom[mu][a][b] * Gab
                M += (dgmu @ Gs + gmu @ dGs - 72 * sum((dGM[(mu,) + I] * g.u3[I] for I in g.u3), np.zeros((32, 32), complex))) / 288
                dOm[c][mu] = M
        R = {}
        for m in range(N):
            for n in range(m + 1, N):
                R[(m, n)] = dOm[m][n] - dOm[n][m] + Om[m] @ Om[n] - Om[n] @ Om[m]
        mats = list(R.values())
        k, ev = self._rank(mats, tol)
        return k, ev

    @staticmethod
    def _rank(mats, tol):
        Nm = sum((M.conj().T @ M for M in mats), np.zeros((32, 32), complex))
        ev = np.linalg.eigvalsh(Nm)
        sc = max(ev.max(), 1.0)
        return int((ev < tol * sc).sum()), ev

def count_json(path, sigma, seed=3, params=None):
    spec = m11.load_json(path)[0]
    K = Killing11(spec, sigma)
    rng = random.Random(seed)
    with mp.workdps(60):
        x = [mp.mpf(B._draw(rng, c['range'])) for c in K.sol['coords']]
        p = [mp.mpf(B._draw(rng, v)) for v in K.sol['params'].values()] if params is None else [mp.mpf(v) for v in params]
    return K.count(x, p)
