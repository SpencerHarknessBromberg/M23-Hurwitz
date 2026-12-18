# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import json
from collections import Counter
from math import isqrt
from pathlib import Path
import sympy as sp
from verify_m23_width11_corner_descent import (ID, build, closure, inv, mul,
                                                orbits, pair_key, klein_dessins)
if not __debug__:
    raise RuntimeError('Verification requires assertions')

def conjugate(h,g):
    return mul(mul(h,g),inv(h))

def rotations(g,r):
    ans=[ID]
    for _ in range(1,r):
        ans.append(mul(g,ans[-1]))
    assert len(set(ans))==r and mul(g,ans[-1])==ID
    return ans

def quartic():
    X=sp.Symbol('X')
    f=sp.Poly(X**4+22*X**2+297,X)
    assert f.is_irreducible and isqrt(297)**2!=297
    assert sp.expand((X**2+11)**2+16*11)==f.as_expr()
    G,_=f.galois_group()
    assert G.order()==8 and not G.is_abelian and G.is_dihedral
    return dict(coefficients=[int(a) for a in f.all_coeffs()],order=8,group='dihedral')

def check():
    from contextlib import redirect_stdout
    import sys
    with redirect_stdout(sys.stderr):
        trees=[pair_key(*p) for p in klein_dessins()]
    assert len(set(trees))==2
    corners,locate=build()
    rows=[]
    for home,(k,width,t) in enumerate(corners):
        if width!=3: continue
        a,u,v,s,r=t
        b,c=mul(u,v),mul(s,r)
        assert mul(a,mul(b,c))==ID
        core,small,large=closure([a,b]),closure([u,v]),closure([s,r])
        assert (len(core),len(small),len(large))==(660,6,660)
        B,C=rotations(b,3),rotations(c,11)
        assert set(C)=={h for h in large if conjugate(h,c)==c}
        assert set(C)=={h for h in core if conjugate(h,c)==c}
        matches=Counter(mul(x,inv(y)) for x in core if conjugate(x,c) in C
                        for y in large if conjugate(x,c)==conjugate(y,c))
        assert matches==Counter({g:55 for g in C})
        flags={}
        for orbit in orbits([a,b]):
            if len(orbit)==1: continue
            pos={p:i for i,p in enumerate(orbit)}
            key=pair_key([pos[b[p]] for p in orbit],[pos[a[p]] for p in orbit])
            fixed=sorted(p for p in orbit if b[p]==p)
            assert len(fixed)==2 and len({tuple(g[p] for p in orbit) for g in core})==660
            flags[trees.index(key)]=fixed
        assert sorted(flags)==[0,1]
        tab=Counter()
        for x in core:
            bx=conjugate(x,b)
            if bx not in B: continue
            bits=tuple(int(x[flags[j][0]]==flags[j][1]) for j in [0,1])
            assert all({x[p] for p in pair}==set(pair) for pair in flags.values())
            ys=[y for y in small if conjugate(y,b)==bx]
            assert len(ys)==3
            pairs=set()
            for y in ys:
                w=mul(x,inv(y))
                assert conjugate(w,b)==b
                U,V=conjugate(w,u),conjugate(w,v)
                assert mul(U,V)==b
                pairs.add((U,V))
                for h in C:
                    S,R=conjugate(h,s),conjugate(h,r)
                    assert mul(S,R)==c
                    dest=locate((a,U,V,S,R))
                    assert dest is not None and corners[dest][1]==3
                    tab[bits,corners[dest][0]]+=1
            assert len(pairs)==3
        assert sum(tab.values())==396 and sorted(tab.values())==[99]*4
        controls=[j for j in [0,1] if all(bool(bits[j])==(dest!=k) for bits,dest in tab)]
        assert len(controls)==1
        assert locate(t)==home
        rows.append(dict(component=k,tree=controls[0],transports11=sum(matches.values()),
                         destinations=[[*bits,dest,n] for (bits,dest),n in sorted(tab.items())]))
    assert [r['component'] for r in rows]==[0,1,2,3]
    for row in rows:
        expected={r['component'] for r in rows if r['tree']==row['tree']}
        assert len(expected)==2 and {t[2] for t in row['destinations']}==expected
    return dict(quartic=quartic(),corners=rows,twist_checks=sum(t[3] for row in rows for t in row['destinations']))
if __name__=='__main__':
    print(json.dumps(check(),indent=2,sort_keys=True))
