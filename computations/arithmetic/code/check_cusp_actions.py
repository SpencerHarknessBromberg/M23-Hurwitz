# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from pathlib import Path
import json,re
import verify_m23_hurwitz_certificate as H
mul,inv=H.compose,H.inverse
I=tuple(range(24))
def closure(a,b):
    L=[I]
    S=set(L)
    for x in L:
        for g in (a,b):
            y=mul(x,g)
            if y not in S:
                S.add(y)
                L.append(y)
    return S

def orbits(a,b):
    left=set(range(1,24))
    while left:
        o=[min(left)]
        left.remove(o[0])
        for i in o:
            for j in (a[i],b[i]):
                if j in left:
                    left.remove(j)
                    o.append(j)
        yield o

def maps(src,dst):
    def extend(todo,h):
        if not todo:
            yield tuple(h[i] for i in range(24))
            return
        o=todo[0]
        for j in range(1,24):
            if j in h.values(): continue
            f={o[0]:j}
            for i in o:
                for a,b in zip(src,dst):
                    f.setdefault(a[i],b[f[i]])
            if len(set(f.values()))==len(o) and all(f[a[i]]==b[f[i]] for i in o for a,b in zip(src,dst)):
                yield from extend(todo[1:],h|f)
    yield from extend(list(orbits(*src)),{0:0})

def key(t): return H.canonical_tuple_and_key(t)[1]

def check(rows):
    ids={key(t):j for j,t in enumerate(rows)}
    zero=len(rows)==24
    assert len(ids)==len(rows) in (2,24)
    packets=set()
    transport_count=0
    twist_count=0
    for j,(a,b,c,d) in enumerate(rows):
        n=mul(a,b)
        A,B=closure(n,c),closure(a,b)
        assert len(A)==60 and len(B)==(4 if zero else 12)
        O={len(o):o for o in orbits(n,c)}
        fixed=[[i for i in O[k] if n[i]==i] for k in ([6,10] if zero else [5])]
        assert all(len(f)==2 for f in fixed)
        flags=[f[0] for f in fixed]
        order=H.permutation_order(n)
        assert order==(2 if zero else 3)
        twists=[H.power(n,j) for j in range(order)]
        tab={}
        for m in {n,inv(n)}:
            ys=[I] if zero else [next(maps((n,a),(m,w)),None) for w in B]
            for v in A:
                for x in maps((n,c),(m,v)):
                    assert all({x[i] for i in f}==set(f) for f in fixed)
                    bits=tuple(x[i]!=i for i in flags)
                    for y in ys:
                        if y is None: continue
                        z=mul(inv(y),x)
                        assert H.conjugate_standard(n,z)==n
                        transport_count+=1
                        outcomes=set()
                        for h in twists:
                            q=mul(z,h)
                            u,v=H.conjugate_standard(a,q),H.conjugate_standard(b,q)
                            assert mul(u,v)==n
                            outcomes.add(ids[key((u,v,c,d))])
                            twist_count+=1
                        assert len(outcomes)==1
                        r=outcomes.pop()
                        assert tab.setdefault(bits,r)==r
        assert tab[(False,)*len(flags)]==j
        assert len(set(tab.values()))==2**len(flags)
        packets.add(tuple(sorted(tab.values())))
    assert len(packets)==(6 if zero else 1)
    assert set().union(*map(set,packets))==set(range(len(rows)))
    assert sum(map(len,packets))==len(rows)
    print('TRANSPORTS',transport_count,'TWIST_CHECKS',twist_count)
    print(len(rows),'cusps, packets',sorted(packets))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions required')
    lines=(Path(__file__).resolve().parents[2]/'gap/m23_width1_cusps.g').read_text().splitlines()
    assert len(lines)==3
    for line,n in zip(lines,[2,2,24]):
        rows=json.loads(re.sub(r'PermList\((\[[0-9,]+\])\)',r'\1',line.split(':=')[1].strip(' ;')))
        assert len(rows)==n
        check([tuple((0,*a) for a in t) for t in rows])
