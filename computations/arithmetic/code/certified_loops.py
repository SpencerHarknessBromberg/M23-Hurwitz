# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from flint import acb, arb
from functools import lru_cache

def loops(N,D):
    if not __debug__: raise RuntimeError("Assertions required")
    n=N.degree()
    assert n>D.degree() and abs(N[n])>0
    @lru_cache(None)
    def fiber(x,y):
        f=N-D*(acb(x,y)/2)
        roots=f.roots(tol=1e-38,maxprec=480)
        assert len(roots)==n
        out=[]
        for z in roots:
            c=z.mid()
            r=(n+1)*abs(f(c)/f.derivative()(c))+arb("1e-50")
            assert r<arb("1e-20")
            e=arb(0,r)
            box=c+acb(e,e)
            assert all(abs(box-u)>0 for u in out)
            out.append(box)
        return out
    def segment(a,b,depth=0):
        assert depth<15
        u,v=fiber(*a),fiber(*b)
        z=acb(*a)/2
        d=abs(z-acb(*b)/2)
        R=min(abs(z).lower(),abs(z-1).lower())
        if d<R/2:
            der=(N-D*z).derivative()
            p=[]
            for x in u:
                bound=d*abs(D(x)/der(x))/(1-d/R)**2
                hits=[j for j,y in enumerate(v) if not abs(x-y)>bound]
                if len(hits)!=1: break
                p.append(hits[0])
            if len(set(p))==n: return p
        m=tuple((x+y)/2 for x,y in zip(a,b))
        l=segment(a,m,depth+1)
        r=segment(m,b,depth+1)
        return [r[i] for i in l]
    def walk(c):
        points=[(c+(1-c)*x,(1-c)*y) for x,y in [(1,0),(0,1),(-1,0),(0,-1),(1,0)]]
        p=list(range(n))
        for a,b in zip(points,points[1:]):
            step=segment(a,b)
            p=[step[i] for i in p]
        return p
    return walk(0),walk(2)
