"""Uplift of minimal Romans F(4) sugra (m = sqrt2 g/3) to massive IIA, Cvetic-Lu-Pope hep-th/9906221 as in Dibitetto-Petri 1807.07768 (3.14)-(3.17), string frame.
build(X names, g6, gi, sq, Xs (scalar X), B (dict (i,j)->expr), A0 (list), Ai (list of 3 lists), g, metric6) -> spec pieces"""
import sympy as sp, itertools
from sympy import LeviCivita
from sympy.combinatorics import Permutation
eps={(0,1,2):1,(1,2,0):1,(2,0,1):1,(0,2,1):-1,(2,1,0):-1,(1,0,2):-1}
def hodge(comp,p,gi,sq,n=6):
    full={}
    for k,v in comp.items():
        for perm in itertools.permutations(range(p)):
            full[tuple(k[i] for i in perm)]=Permutation(list(perm)).signature()*v
    up={}
    for idx in itertools.permutations(range(n),p):
        val=0
        for low,v in full.items():
            t=v
            for a,b in zip(idx,low):
                t=t*gi[a,b]
                if t==0: break
            val+=t
        if val!=0: up[idx]=val
    out={}
    for rest in itertools.combinations(range(n),n-p):
        val=sum(v*LeviCivita(*idx,*rest) for idx,v in up.items())/sp.factorial(p)*sq
        if val!=0: out[rest]=val
    return out
def fstr(comp,X):
    return "+".join(f"({sp.sstr(v)})*"+"*".join("d"+X[i] for i in k) for k,v in comp.items()) or "0"
def build(X, g6, gi, sq, Xs, B, A0, Ai, g, metric6, theta=None):
    fs={str(v):v for e in [Xs]+list(A0)+[c for A in Ai for c in A]+list(B.values())+list(g6) for v in sp.sympify(e).free_symbols}
    xs=[fs.get(x,sp.Symbol(x)) for x in X]
    m=sp.sqrt(2)*g/3
    def d1(c):
        return {(i,j):sp.diff(c[j],xs[i])-sp.diff(c[i],xs[j]) for i in range(6) for j in range(i+1,6) if sp.diff(c[j],xs[i])-sp.diff(c[i],xs[j])!=0}
    def w11(a,b):
        return {(i,j):a[i]*b[j]-a[j]*b[i] for i in range(6) for j in range(i+1,6) if a[i]*b[j]-a[j]*b[i]!=0}
    def add(*ds):
        o={}
        for c,dd in ds:
            for k,v in dd.items(): o[k]=o.get(k,0)+c*v
        return {k:v for k,v in o.items() if v!=0}
    H2=add((1,d1(A0)),(sp.sqrt(2)*m,B))
    Fi=[add((1,d1(Ai[i])),*[(g*v/2,w11(Ai[j],Ai[k])) for (ii,j,k),v in eps.items() if ii==i]) for i in range(3)]
    F3={}
    for (i,j),v in B.items():
        for k in range(6):
            dv=sp.diff(v,xs[k])
            if dv==0 or k in (i,j): continue
            idx=(k,i,j); srt=tuple(sorted(idx)); F3[srt]=F3.get(srt,0)+Permutation([srt.index(x) for x in idx]).signature()*dv
    F3={k:v for k,v in F3.items() if v!=0}
    sF3=fstr(hodge(F3,3,gi,sq),X); sH2=fstr(hodge(H2,2,gi,sq),X)
    def one(c): return "+".join(f"({sp.sstr(v)})*d{x}" for v,x in zip(c,X) if v!=0) or "0"
    th=theta or ["(-(-sin(ps)*dth+cos(ps)*sin(th)*dph))","(-(cos(ps)*dth+sin(ps)*sin(th)*dph))","(-(dps+cos(th)*dph))"]
    d={"XX":sp.sstr(Xs),"gg":sp.sstr(g),"mm":sp.sstr(m),"c":"cos(xi)","s":"sin(xi)","Dl":"XX*c**2+XX**(-3)*s**2",
       "U":"XX**(-6)*s**2-3*XX**2*c**2+4*XX**(-2)*c**2-6*XX**(-2)",
       "h0":f"({th[0]}-gg*({one(Ai[0])}))","h1":f"({th[1]}-gg*({one(Ai[1])}))","h2":f"({th[2]}-gg*({one(Ai[2])}))",
       "e3":"h0*h1*h2","sF3":sF3,"sH2":sH2,"H2":fstr(H2,X) ,"F3":fstr(F3,X) or "0",
       "Fi0":fstr(Fi[0],X),"Fi1":fstr(Fi[1],X),"Fi2":fstr(Fi[2],X)}
    F4=("-sqrt(2)/6*gg**(-3)*s**(1/3)*c**3*Dl**(-2)*U*dxi*e3-sqrt(2)*gg**(-3)*s**(4/3)*c**4*Dl**(-2)*XX**(-3)*d(XX)*e3"
        "-sqrt(2)/gg*s**(1/3)*c*XX**4*sF3*dxi+1/sqrt(2)*s**(4/3)*XX**(-2)*sH2"  # sign of the *H2 term opposite to 1807.07768 (3.17); fixed by the field equations
        
        "+gg**(-2)/sqrt(2)*s**(1/3)*c*(Fi0*h0+Fi1*h1+Fi2*h2)*dxi"
        "-gg**(-2)/(4*sqrt(2))*s**(4/3)*c**2*Dl**(-1)*XX**(-3)*2*(Fi0*h1*h2+Fi1*h2*h0+Fi2*h0*h1)")
    hh=[f"({th[i]}-gg*({one(Ai[i])}))" for i in range(3)]
    met=(f"s**(-1/3)*XX**(-1/2)*Dl**(1/2)*(({metric6})+2*gg**(-2)*XX**2*(dxi**2+1/4*Dl**(-1)*XX**(-3)*c**2*({hh[0]}**2+{hh[1]}**2+{hh[2]}**2)))")
    return dict(definitions=d, metric=met, dilaton="log(s**(-5/6)*Dl**(1/4)*XX**(-5/4))", F0="mm",
                F2="s**(2/3)/sqrt(2)*H2" if H2 else "0", H=("s**(2/3)*F3+" if F3 else "")+("1/gg*s**(-1/3)*c*H2*dxi" if H2 else "0"), F4=F4, frame="string")
