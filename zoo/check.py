"""Pointwise equations-of-motion checker (the one CI uses). See zoo/symbolic.py for the
fully symbolic version, which is slower but useful as an independent cross-check.

run_solution returns {sigma: [max Einstein residual, max Maxwell residual]} for sigma = +1, -1,
where sigma is the sign of epsilon_{01234} in the solution's own coordinate order.
"""
import itertools, random, mpmath as mp
import sympy as sp
from zoo.symbolic import PERMS
mp.mp.dps = 50
def check_point(X, g, A, ell, pt, sigma=1, full=False):
    n=5; sub={X[i]:pt[i] for i in range(n)}
    ev=lambda e: mp.mpf(sp.N(sp.sympify(e).subs(sub),60)) if e!=0 else mp.mpf(0)
    G=[[ev(g[a,b]) for b in range(n)] for a in range(n)]
    dG=[[[ev(sp.diff(g[a,b],X[c])) for c in range(n)] for b in range(n)] for a in range(n)]
    ddG=[[[[ev(sp.diff(g[a,b],X[c],X[d])) for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]
    dA=[[ev(sp.diff(A[b],X[a])) for b in range(n)] for a in range(n)]   # dA[a][b]=d_a A_b
    ddA=[[[ev(sp.diff(A[b],X[a],X[c])) for c in range(n)] for b in range(n)] for a in range(n)]  # d_c d_a A_b
    Gm=mp.matrix(G); Gi=Gm**-1
    gi=[[Gi[a,b] for b in range(n)] for a in range(n)]
    dgi=[[[ -sum(gi[a][p]*dG[p][q][c]*gi[q][b] for p in range(n) for q in range(n)) for c in range(n)] for b in range(n)] for a in range(n)]
    R=range(n)
    Gam=[[[sum(gi[a][d]*(dG[d][b][c]+dG[d][c][b]-dG[b][c][d]) for d in R)/2 for c in R] for b in R] for a in R]
    dGam=[[[[sum(dgi[a][d][e]*(dG[d][b][c]+dG[d][c][b]-dG[b][c][d]) + gi[a][d]*(ddG[d][c][b][e]+ddG[d][b][c][e]-ddG[b][c][d][e]) for d in R)/2
             for e in R] for c in R] for b in R] for a in R]   # d_e Gamma^a_bc
    Ric=[[sum(dGam[a][b][d][a]-dGam[a][b][a][d] + sum(Gam[a][a][e]*Gam[e][b][d]-Gam[a][d][e]*Gam[e][b][a] for e in R) for a in R) for d in R] for b in R]
    F=[[dA[a][b]-dA[b][a] for b in R] for a in R]
    dF=[[[ddA[a][b][c]-ddA[b][a][c] for c in R] for b in R] for a in R]  # d_c F_ab
    Fup=[[sum(gi[a][p]*F[p][q]*gi[q][b] for p in R for q in R) for b in R] for a in R]
    dFup=[[[sum(dgi[a][p][c]*F[p][q]*gi[q][b]+gi[a][p]*dF[p][q][c]*gi[q][b]+gi[a][p]*F[p][q]*dgi[q][b][c] for p in R for q in R) for c in R] for b in R] for a in R]
    F2=sum(F[a][b]*Fup[a][b] for a in R for b in R)
    lam=0 if ell is None else 4/mp.mpf(sp.N(ell,60))**2
    E=[[Ric[a][b]-2*(sum(F[a][c]*gi[c][d]*F[b][d] for c in R for d in R)-G[a][b]*F2/6)+lam*G[a][b] for b in R] for a in R]
    detg=mp.det(Gm); sq=mp.sqrt(-detg)   # det g < 0 for signature (-,+,+,+,+)
    dsq=[sq/2*sum(gi[a][b]*dG[a][b][c] for a in R for b in R) for c in R]
    def S(c,d,e,x=None):
        tot=0; dtot=0
        for (p,s) in PERMS:
            if p[2]==c and p[3]==d and p[4]==e:
                tot+=s*Fup[p[0]][p[1]]
                if x is not None: dtot+=s*dFup[p[0]][p[1]][x]
        if x is None: return sigma*sq*tot/2
        return sigma*(dsq[x]*tot+sq*dtot)/2
    M=[]
    s3=mp.sqrt(3)
    for (a,b,c,d) in itertools.combinations(R,4):
        dS=S(b,c,d,a)-S(a,c,d,b)+S(a,b,d,c)-S(a,b,c,d)
        FF=2*(F[a][b]*F[c][d]-F[a][c]*F[b][d]+F[a][d]*F[b][c])
        M.append(dS+2/s3*FF)
    if full:
        return E, M
    return max(abs(E[a][b]) for a in R for b in R), max(abs(m) for m in M)

def run_solution(mod, nparam=2, npts=3, seed=7):
    with mp.workdps(50):
        return _run_solution(mod, nparam, npts, seed)

def _run_solution(mod, nparam, npts, seed):
    Rn=random.Random(seed); worst={1:[0,0],-1:[0,0]}
    for _ in range(nparam):
        p={k:gen(Rn) for k,gen in mod.PARAMS.items()}
        X,g,A,ell=mod.build(p)
        for _ in range(npts):
            pt=[mod.COORDS[x](Rn) for x in X]
            for sig in (1,-1):
                e,m=(check_point_fd if getattr(mod,'FD',False) else check_point)(X,g,A,ell,pt,sig)
                worst[sig][0]=max(worst[sig][0],e); worst[sig][1]=max(worst[sig][1],m)
    return worst


# ---- finite-difference variant (for large expressions, e.g. non-axisymmetric multi-centre) ----
_D1 = [(-2, mp.mpf(1) / 12), (-1, mp.mpf(-8) / 12), (1, mp.mpf(8) / 12), (2, mp.mpf(-1) / 12)]

def check_point_fd(X, g, A, ell, pt, sigma=1):
    """Same residuals as check_point, with derivatives of g and A by nested 4th-order finite
    differences in 110-digit arithmetic (truncation ~1e-60), so residuals of true solutions sit far
    below the 1e-30 threshold."""
    with mp.workdps(110):
        n = 5
        gf = [[sp.lambdify(X, g[a, b], 'mpmath') for b in range(n)] for a in range(n)]
        Af = [sp.lambdify(X, sp.sympify(a_), 'mpmath') for a_ in A]
        x0 = [mp.mpf(sp.N(c, 120)) for c in pt]
        free = set().union(*[sp.sympify(e).free_symbols for e in list(g) + list(A)])
        act = [i for i in range(n) if X[i] in free]
        h1, h2 = mp.mpf('1e-30'), mp.mpf('1e-15')
        def G(x): return [[mp.mpmathify(gf[a][b](*x)) for b in range(n)] for a in range(n)]
        def Av(x): return [mp.mpmathify(f(*x)) for f in Af]
        def d(fn, x, h):
            out = []
            for mu in range(n):
                if mu not in act:
                    v = fn(x); out.append(_zero(v)); continue
                acc = None
                for k, w in _D1:
                    y = list(x); y[mu] += k * h
                    v = _scal(fn(y), w / h); acc = v if acc is None else _plus(acc, v)
                out.append(acc)
            return out
        dG = d(G, x0, h1)                                  # dG[c][a][b]
        ddG = d(lambda y: d(G, y, h1), x0, h2)             # ddG[d][c][a][b]
        dA = d(Av, x0, h1)
        ddA = d(lambda y: d(Av, y, h1), x0, h2)
        # convert to the index layout of check_point and reuse its algebra via sympy-free path
        return _residuals_from_derivs(G(x0), dG, ddG, Av(x0), dA, ddA, ell, sigma)

def _zero(v):
    return [_zero(u) for u in v] if isinstance(v, list) else mp.mpf(0)
def _scal(v, s):
    return [_scal(u, s) for u in v] if isinstance(v, list) else v * s
def _plus(a, b):
    return [_plus(u, w) for u, w in zip(a, b)] if isinstance(a, list) else a + b

def _residuals_from_derivs(G, dGc, ddGc, A0, dAc, ddAc, ell, sigma):
    R = range(5)
    dG = [[[dGc[c][a][b] for c in R] for b in R] for a in R]                 # dG[a][b][c] = d_c g_ab
    ddG = [[[[ddGc[dd][c][a][b] for dd in R] for c in R] for b in R] for a in R]   # d_d d_c g_ab
    dA = [[dAc[a][b] for b in R] for a in R]                                  # dA[a][b] = d_a A_b
    ddA = [[[ddAc[c][a][b] for c in R] for b in R] for a in R]               # d_c d_a A_b
    Gm = mp.matrix(G); Gi = Gm**-1
    gi = [[Gi[a, b] for b in R] for a in R]
    dgi = [[[-sum(gi[a][p] * dG[p][q][c] * gi[q][b] for p in R for q in R) for c in R] for b in R] for a in R]
    Gam = [[[sum(gi[a][d] * (dG[d][b][c] + dG[d][c][b] - dG[b][c][d]) for d in R) / 2 for c in R] for b in R] for a in R]
    dGam = [[[[sum(dgi[a][d][e] * (dG[d][b][c] + dG[d][c][b] - dG[b][c][d]) + gi[a][d] * (ddG[d][c][b][e] + ddG[d][b][c][e] - ddG[b][c][d][e]) for d in R) / 2
               for e in R] for c in R] for b in R] for a in R]
    Ric = [[sum(dGam[a][b][d][a] - dGam[a][b][a][d] + sum(Gam[a][a][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][a] for e in R) for a in R) for d in R] for b in R]
    F = [[dA[a][b] - dA[b][a] for b in R] for a in R]
    dF = [[[ddA[a][b][c] - ddA[b][a][c] for c in R] for b in R] for a in R]
    Fup = [[sum(gi[a][p] * F[p][q] * gi[q][b] for p in R for q in R) for b in R] for a in R]
    dFup = [[[sum(dgi[a][p][c] * F[p][q] * gi[q][b] + gi[a][p] * dF[p][q][c] * gi[q][b] + gi[a][p] * F[p][q] * dgi[q][b][c] for p in R for q in R) for c in R] for b in R] for a in R]
    F2 = sum(F[a][b] * Fup[a][b] for a in R for b in R)
    lam = 0 if ell is None else 4 / mp.mpf(sp.N(ell, 120))**2
    E = [[Ric[a][b] - 2 * (sum(F[a][c] * gi[c][d] * F[b][d] for c in R for d in R) - G[a][b] * F2 / 6) + lam * G[a][b] for b in R] for a in R]
    detg = mp.det(Gm); sq = mp.sqrt(-detg)
    dsq = [sq / 2 * sum(gi[a][b] * dG[a][b][c] for a in R for b in R) for c in R]
    def S(c, d, e, x=None):
        tot = 0; dtot = 0
        for (p, s) in PERMS:
            if p[2] == c and p[3] == d and p[4] == e:
                tot += s * Fup[p[0]][p[1]]
                if x is not None:
                    dtot += s * dFup[p[0]][p[1]][x]
        return sigma * sq * tot / 2 if x is None else sigma * (dsq[x] * tot + sq * dtot) / 2
    M = []
    for (a, b, c, d) in itertools.combinations(R, 4):
        dS = S(b, c, d, a) - S(a, c, d, b) + S(a, b, d, c) - S(a, b, c, d)
        FF = 2 * (F[a][b] * F[c][d] - F[a][c] * F[b][d] + F[a][d] * F[b][c])
        M.append(dS + 2 / mp.sqrt(3) * FF)
    return max(abs(E[a][b]) for a in R for b in R), max(abs(m) for m in M)
