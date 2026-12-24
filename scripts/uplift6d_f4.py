"""Uplift of D=6 Romans F(4) U(1)^2 truncation (m=2g/3) to massive IIA, Cvetic-Lu-Pope as in Faedo-Nunez-Rosen 2111.13660 (2.6)-(2.10).
build(X6 names, g6 Matrix, gi, sq, A1, A2 (comps), X1, X2, g, metric6 string) -> dict(definitions, metric, dilaton, F0, F4_dual)"""
import sympy as sp, itertools
from sympy import LeviCivita
from sympy.combinatorics import Permutation
def hodge(comp, p, gi, sq, n=6):
    # comp: dict sorted tuple -> value (p-form). returns dict for (n-p)-form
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
def build(X, g6, gi, sq, A1, A2, X1, X2, g, metric6, sF_sign=-1, sX_sign=-1, B=None, sB=1, direct=False, sH_sign=1, sBs_sign=1, sFF=1):   # sX=-1: relative sign of the *dX term opposite to (2.10) of 2111.13660, fixed by the field equations
    fs={str(v):v for e in list(A1)+list(A2)+[X1,X2]+list(g6)+list((B or {}).values()) for v in sp.sympify(e).free_symbols}
    xs=[fs.get(x,sp.Symbol(x)) for x in X]
    def oneform(c): return "+".join(f"({sp.sstr(v)})*d{x}" for v,x in zip(c,X) if v!=0) or "0"
    def two(c):
        out={}
        for i in range(6):
            for j in range(i+1,6):
                v=sp.diff(c[j],xs[i])-sp.diff(c[i],xs[j])
                if v!=0: out[(i,j)]=v
        return out
    sF=[fstr(hodge(two(A),2,gi,sq),X) for A in (A1,A2)]
    X0=(X1*X2)**sp.Rational(-3,2)
    sdX=[fstr(hodge({(i,):sp.diff(Xa,xs[i]) for i in range(6) if sp.diff(Xa,xs[i])!=0},1,gi,sq),X) for Xa in (X0,X1,X2)]
    vol="("+sp.sstr(sq)+")*"+"*".join("d"+x for x in X)
    d={"X0":sp.sstr(X0),"X1":sp.sstr(X1),"X2":sp.sstr(X2),"gg":str(g),
       "m0":"sin(xi)","m1":"cos(xi)*sin(eta)","m2":"cos(xi)*cos(eta)",
       "Dl":"X0*m0**2+X1*m1**2+X2*m2**2",
       "s1":f"(dph1-gg*({oneform(A1)}))","s2":f"(dph2-gg*({oneform(A2)}))",
       "U":"2*(X0**2*m0**2+X1**2*m1**2+X2**2*m2**2)-(4/3*X0+2*(X1+X2))*Dl",
       "sF1":sF[0],"sF2":sF[1],"sdX0":sdX[0],"sdX1":sdX[1],"sdX2":sdX[2],"vol6":vol}
    W=(f"gg*U*vol6+({sF_sign})/gg**2*(X1**(-2)*m1*sF1*d(m1)*s1+X2**(-2)*m2*sF2*d(m2)*s2)"
       f"+({sX_sign})/gg*(m0/X0*sdX0*d(m0)+m1/X1*sdX1*d(m1)+m2/X2*sdX2*d(m2))")
    a1=oneform(A1); a2=oneform(A2)
    extra={}
    if B:
        Bs=fstr(B,X); d['B6']=Bs
        W+=(f"+({sB})*(-1/(4*gg**3*Dl)*d(B6)*(X2*m2**2*d(m1**2)-X1*m1**2*d(m2**2))*s1*s2"
            "+X0/(12*gg**3*Dl)*B6*d(m1**2)*d(m2**2)*s1*s2)")
        extra=dict(F2="-(gg/3)*m0**(2/3)*B6", H="d(-1/2*m0**(2/3)*B6)")
        H3={}
        for (i,j),v in B.items():
            for k in range(6):
                if k in (i,j): continue
                dv=sp.diff(v,xs[k])
                if dv==0: continue
                idx=[k,i,j]; srt=sorted(idx); sgn=Permutation([srt.index(q) for q in idx]).signature()
                H3[tuple(srt)]=H3.get(tuple(srt),0)+sgn*dv
        d['sH']=fstr(hodge(H3,3,gi,sq),X); d['sBB']=fstr(hodge(B,2,gi,sq),X)
    if direct:
        d['F1']=fstr(two(A1),X); d['F2v']=fstr(two(A2),X)
        F4=("m0**(-2/3)/(2*gg**3*Dl)*(U/(2*Dl)*d(m1**2)*d(m2**2)*s1*s2"
            "-X1*X2/Dl*(m0**2*X0**2/(X1*X2)*(m1**2*d(X1/X0)*d(m2**2)-m2**2*d(X2/X0)*d(m1**2))-m1**2*m2**2*d(log(X1/X2))*d(m0**2))*s1*s2"
            f"+({sFF})*gg*(F1*(X2*m2**2*d(m1**2)+(X0*m0**2+X2*m2**2)*d(m2**2))*s2+F2v*(X1*m1**2*d(m2**2)+(X0*m0**2+X1*m1**2)*d(m1**2))*s1))")
        if B:
            F4+=(f"+({sH_sign})/(4*gg)*X1**2*X2**2*m0**(-2/3)*sH*d(m0**2)"
                 f"-({sBs_sign})*3*(2*gg/3)**2/(4*gg)*m0**(4/3)/(X1*X2)*sBB")
        extra['F4']=F4
    met=(f"m0**(-1/3)*(X1*X2)**(-1/4)*(Dl**(1/2)*({metric6})+gg**(-2)*Dl**(-1/2)*(cos(xi)**2*dxi**2/X0"
         f"+((-sin(xi)*sin(eta)*dxi+cos(xi)*cos(eta)*deta)**2+m1**2*(dph1-gg*({a1}))**2)/X1"
         f"+((-sin(xi)*cos(eta)*dxi-cos(xi)*sin(eta)*deta)**2+m2**2*(dph2-gg*({a2}))**2)/X2))")
    return dict(definitions=d, metric=met, dilaton="log(m0**(-5/6)*Dl**(1/4)*(X1*X2)**(-5/8))", F0="2*gg/3", frame="string", **({} if direct else {"F4_dual":W}), **extra)
