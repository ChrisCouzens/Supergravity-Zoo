"""Uplift of D=7 U(1)^2 gauged sugra (with S^5_3) to 11d, formula of Cheung-Fry-Gauntlett-Sparks 2204.02990 app. A (g_c=1).
build(coords7, g7 (sympy Matrix), A12, A34 (lists of comps), S (dict {(i,j,k):expr}), l1, l2, sstar=+1) -> (metric_str, G_str)"""
import sympy as sp, itertools
from sympy import LeviCivita
def sstr(e): return sp.sstr(e)
def oneform(comps, X):
    return "+".join(f"({sstr(c)})*d{x}" for c,x in zip(comps,X) if c!=0) or "0*d"+X[0]
def hodge3(S, g, X, gi=None, sq=None):
    n=len(X)
    if gi is None: gi=g.inv()
    if sq is None: sq=sp.sqrt(-g.det())
    # full antisymmetric S_{abc}
    Sfull={}
    for (i,j,k),v in S.items():
        for p in itertools.permutations(range(3)):
            idx=(i,j,k); q=tuple(idx[m] for m in p)
            Sfull[q]=Sfull.get(q,0)+sp.combinatorics.Permutation(list(p)).signature()*v
    # raise
    Su={}
    for (a,b,c),v in Sfull.items():
        pass
    out={}
    for rest in itertools.combinations(range(n),4):
        val=0
        for (a,b,c),v in Sfull.items():
            # S^{abc}: raise with gi (assume block structure ok, do general)
            pass
        out[rest]=0
    # general raise
    Sup={}
    keys=list(Sfull.keys())
    for a,b,c in itertools.permutations(range(n),3):
        val=sum(gi[a,d]*gi[b,e]*gi[c,f]*Sfull.get((d,e,f),0) for d in range(n) if gi[a,d]!=0 for e in range(n) if gi[b,e]!=0 for f in range(n) if gi[c,f]!=0)
        if val!=0: Sup[(a,b,c)]=val
    terms=[]
    for rest in itertools.combinations(range(n),4):
        val=sum(v*LeviCivita(a,b,c,*rest) for (a,b,c),v in Sup.items())/6*sq
        if val!=0: terms.append(f"({sstr(val)})*"+"*".join("d"+X[r] for r in rest))
    return "+".join(terms)
def build(X, g7, A12, A34, S, l1, l2, sstar=1, metric7=None, gi=None, sq=None):
    sS=hodge3(S,g7,X,gi,sq)
    Sstr="+".join(f"({sstr(v)})*d{X[i]}*d{X[j]}*d{X[k]}" for (i,j,k),v in S.items())
    a12=oneform(A12,X); a34=oneform(A34,X)
    d={"L1":sstr(l1),"L2":sstr(l2),"w0":"sin(xi)","w1":"cos(xi)*cos(th)","w2":"cos(xi)*sin(th)",
       "dw0":"cos(xi)*dxi","dw1":"(-sin(xi)*cos(th)*dxi-cos(xi)*sin(th)*dth)","dw2":"(-sin(xi)*sin(th)*dxi+cos(xi)*cos(th)*dth)",
       "Dl":"exp(-4*L1-4*L2)*w0**2+exp(2*L1)*w1**2+exp(2*L2)*w2**2",
       "U":"(exp(-8*L1-8*L2)-2*exp(-2*L1-4*L2)-2*exp(-4*L1-2*L2))*w0**2-(exp(-2*L1-4*L2)+2*exp(2*L1+2*L2))*w1**2-(exp(-4*L1-2*L2)+2*exp(2*L1+2*L2))*w2**2",
       "E1":f"(dch1-({a12}))","E2":f"(dch2-({a34}))","F12":f"d({a12})","F34":f"d({a34})",
       "S5":Sstr or "0*dt*dt*dt","sS5":sS or "0","sg":str(sstar)}
    G=("w1*w2/w0*U*Dl**(-2)*dw1*dw2*E1*E2"
       "+2*w1**2*w2**2*Dl**(-2)*exp(2*L1+2*L2)*(d(L1)-d(L2))*E1*E2*dw0"
       "+2*w0*w1*w2*Dl**(-2)*(exp(-2*L1-4*L2)*w1*dw2*(3*d(L1)+2*d(L2))-exp(-4*L1-2*L2)*w2*dw1*(2*d(L1)+3*d(L2)))*E1*E2"
       "+Dl**(-1)*F12*(w0*w2*exp(-4*L1-4*L2)*dw2-w2**2*exp(2*L2)*dw0)*E2"
       "+Dl**(-1)*F34*(w0*w1*exp(-4*L1-4*L2)*dw1-w1**2*exp(2*L1)*dw0)*E1"
       "-sg*w0*exp(-4*L1-4*L2)*sS5+S5*dw0")
    met=(f"Dl**(1/3)*({metric7})+Dl**(-2/3)*(exp(4*L1+4*L2)*dw0**2+exp(-2*L1)*(dw1**2+w1**2*(dch1-({a12}))**2)+exp(-2*L2)*(dw2**2+w2**2*(dch2-({a34}))**2))")
    return d, met, G
