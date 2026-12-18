# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from itertools import combinations
from math import gcd
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Assertions are required")

def main():
    core=Path(__file__).resolve().parent/'core'
    data=(core/'geometry_certificates/m23_five_branch_clutching.out').read_text()
    vec={l.split()[0]:l.split()[1:] for l in data.splitlines()}
    def get(k):
        return tuple(map(int,vec[k]))
    a,b,k=map(get,['MIXED_Q1_LOCAL','MIXED_Q2_LOCAL','MIXED_CENTRAL_INVOLUTION'])
    I=tuple(range(18))
    def mul(x,y):
        return tuple(y[i] for i in x)
    def power(x,n):
        z=I
        for _ in range(n):
            z=mul(z,x)
        return z
    def support(x):
        y=power(x,5)
        return frozenset(i for i in I if y[i]==i and x[i]!=i)
    assert mul(k,k)==I and all(k[i]!=i for i in I)
    assert mul(a,k)==mul(k,a) and mul(b,k)==mul(k,b)
    assert support(a)==frozenset(get('R10_LOCAL'))
    blocks=[frozenset((i,k[i])) for i in I if i<k[i]]
    sets={frozenset().union(*v) for v in combinations(blocks,5)}
    assert len(sets)==126
    for x in (a,b):
        assert power(x,30)==I
        for j in range(1,30):
            if gcd(j,30)==1:
                assert support(power(x,j))==support(x) and support(x) in sets
    def swap(pairs):
        y=list(I)
        for i,j in pairs:
            y[i],y[j]=y[j],y[i]
        return tuple(y)
    gens=[swap([tuple(q)]) for q in blocks]
    gens.extend(swap(zip(sorted(q),sorted(r))) for q,r in zip(blocks,blocks[1:]))
    assert len(gens)==17
    flags={(S,i) for S in sets for i in S}
    def project(S,i):
        return S,frozenset((i,k[i]))
    quotient={project(*z) for z in flags}
    assert len(flags)==1260 and len(quotient)==630
    def acts(y):
        def image(S):
            return frozenset(y[i] for i in S)
        for S,i in flags:
            T=image(S)
            if (T,y[i]) not in flags:return False
            _,pair=project(S,i)
            if project(T,y[i])!=(T,image(pair)):return False
            if y[k[i]]!=k[y[i]]:return False
        return True
    assert all(acts(g) for g in gens)
    bad=[swap([(i,j)]) for i,j in combinations(I,2) if j!=k[i]]
    assert len(bad)==144 and not any(acts(g) for g in bad)
    doc=json.loads((core/'M23_RECURSIVE_PULLBACK_CERTIFICATE.json').read_text())
    covers=doc['compactified_covers_over_mixed_boundary_base']
    rows=[doc['mixed_boundary']]+[covers[key] for key in
        ('set_stabilizer_base','ten_sheet_pullback_component','five_sheet_kappa_quotient')]
    for row,expected in zip(rows,[1,46,481,241]):
        ram=sum(6*(m-gcd(m,int(e)))//m*n
                for m,hist in zip([3,2,2],row['branch_cycle_histograms'])
                for e,n in hist.items())
        assert 2*expected-2==6*(2*row['genus']-2)+ram
        print('COLORED',row['genus'],'ORDERED',expected,'RAMIFICATION',ram)
    print('CENTRALIZER_GENERATORS 17 FLAG_CHECKS 21420 BROKEN_PAIR_SWAPS_REJECTED 144')
    print('DESCENT_FINITE_INPUTS_PASS')

if __name__=='__main__':
    main()
