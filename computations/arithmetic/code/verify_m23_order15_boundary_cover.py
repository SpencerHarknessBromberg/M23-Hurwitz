# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import json, sys
from fractions import Fraction
from pathlib import Path
import flint
from flint import acb, arb, acb_poly, ctx
from sympy.combinatorics import Permutation, PermutationGroup
sys.path.insert(0, str(Path(__file__).resolve().parent))
import certified_monodromy as cm

DATA = Path(__file__).resolve().parents[1] / 'data' / 'M23_order15_boundary_cover.json'

def q(s):
    f = Fraction(s)
    return flint.fmpq(f.numerator, f.denominator)

def kpoly(coeffs_desc):
    return flint.fmpq_poly([q(c) for c in reversed(coeffs_desc)])

class Field:
    def __init__(self, G):
        self.G = G
    def red(self, a):
        return a % self.G
    def mul(self, a, b):
        return (a * b) % self.G
    def inv(self, a):
        g, s, t = a.xgcd(self.G)
        assert g.degree() == 0
        return (s / g[0]) % self.G

def padd(a, b):
    n = max(len(a), len(b))
    a = [flint.fmpq_poly([0])] * (n - len(a)) + a
    b = [flint.fmpq_poly([0])] * (n - len(b)) + b
    return [x + y for x, y in zip(a, b)]

def pmul(K, a, b):
    out = [flint.fmpq_poly([0])] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = out[i + j] + x * y
    return [K.red(c) for c in out]

def pscale(K, a, c):
    return [K.mul(x, c) for x in a]

def pderiv(a):
    n = len(a) - 1
    return [a[i] * (n - i) for i in range(n)]

def pdivmod_monic(K, a, b):
    a = list(a)
    qt = []
    while len(a) >= len(b):
        c = a[0]
        qt.append(c)
        for j in range(len(b)):
            a[j] = K.red(a[j] - c * b[j])
        a.pop(0)
    return qt, a

def strip(a):
    while len(a) > 1 and a[0].is_zero():
        a = a[1:]
    return a

def reduce_mod(a, ell, r):
    out = []
    for c in a:
        v = flint.fmpq(c(r))
        out.append(int(v.p) * pow(int(v.q), -1, ell) % ell)
    return flint.nmod_poly(list(reversed(out)), ell)

def exact_checks(d):
    G = kpoly(d['G'])
    K = Field(G)
    one = flint.fmpq_poly([1])
    P = [kpoly(c) for c in d['P']]
    Q = [kpoly(c) for c in d['Q']]
    t0 = kpoly(d['t0'])
    D = [one * c for c in (1, -3, 3, -1, 0, 0, 0, 0, 0)]
    P5 = [one]
    for _ in range(5):
        P5 = pmul(K, P5, P)
    N = pmul(K, P5, Q)
    xx1 = [one, -one, flint.fmpq_poly([0])]
    R0 = padd(pmul(K, padd(pscale(K, pmul(K, pderiv(P), Q), one * 5), pmul(K, P, pderiv(Q))), xx1),
              [-c for c in pmul(K, pmul(K, P, Q), [one * 8, one * -5])])
    R0 = strip(R0)
    assert len(R0) == 9
    S = pscale(K, R0, K.inv(R0[0]))
    S2 = pmul(K, S, S)
    E = padd(N, [-K.mul(t0, c) for c in D])
    T, rem = pdivmod_monic(K, E, S2)
    assert all(c.is_zero() for c in rem)
    assert len(T) == 8
    for ell in (10007, 10009, 10037, 10039, 10061, 10067, 10069, 10079, 10091, 10093):
        Gl = flint.nmod_poly([int(Fraction(c).numerator) * pow(int(Fraction(c).denominator), -1, ell) % ell for c in reversed(d['G'])], ell)
        roots = [r for r, m in Gl.factor()[1] if r.degree() == 1]
        if roots:
            c0, c1 = int(roots[0].coeffs()[0]), int(roots[0].coeffs()[1])
            r = (-c0 * pow(c1, -1, ell)) % ell
            break
    else:
        raise AssertionError('no split prime found')
    Pl, Ql, Sl, Tl = (reduce_mod(a, ell, r) for a in (P, Q, S, T))
    xl = flint.nmod_poly([0, 1], ell); x1l = flint.nmod_poly([-1, 1], ell)
    sqfree = all(f.gcd(f.derivative()).degree() == 0 for f in (Pl, Ql, Sl, Tl))
    factors = [Pl, Ql, Sl, Tl, xl, x1l]
    coprime = all(factors[i].gcd(factors[j]).degree() == 0 for i in range(6) for j in range(i + 1, 6))
    assert sqfree and coprime
    assert [len(a)-1 for a in (P,Q,S,T)]==[4,3,8,7]
    assert all(a[0]==one for a in (P,Q,S,T))
    assert all(len(a)<11 for a in (t0,*P,*Q))
    for u,expected in [(8,([12,6,7,10,1],[5,7,0,1],5)),(16,([10,9,6,10,1],[4,12,14,1],7))]:
        assert int(G(u))%17==0 and int(G.derivative()(u))%17!=0
        ps=[reduce_mod(a,17,u) for a in (P,Q,S,T)]
        assert ([int(i) for i in ps[0].coeffs()],[int(i) for i in ps[1].coeffs()],int(reduce_mod([t0],17,u)[0]))==expected
        z=flint.nmod_poly([0,1],17)
        prod=z*(z-1)
        for f in ps: prod*=f
        assert prod.degree()==24 and prod.gcd(prod.derivative()).degree()==0
        print('MOD17',u,expected)
    return G, ell

def acbq(s):
    f = Fraction(s)
    return acb(f.numerator) / f.denominator


def horner(coeffs, th):
    v = acb(0)
    for c in coeffs:
        v = v * th + acbq(c)
    return v


def perm_order(p):
    return Permutation(p).order()


def generated_order(gens):
    return PermutationGroup([Permutation(g) for g in gens]).order()


def compose(p, q):
    return [q[p[i]] for i in range(len(p))]


def conj_class(g, gens):
    seen = {tuple(g)}
    frontier = [tuple(g)]
    invs = [cm.inverse(h) for h in gens]
    while frontier:
        nxt = []
        for x in frontier:
            for h, hi in zip(gens, invs):
                y = tuple(compose(compose(hi, list(x)), h))
                if y not in seen:
                    seen.add(y)
                    nxt.append(y)
        frontier = nxt
    return [list(x) for x in seen]


def certified_monodromy(d):
    G = acb_poly([acbq(c) for c in reversed(d['G'])])
    ctx.prec = 512
    centers, discs = cm.Family(G, acb_poly([0])).start(acb(0), 400)
    ctx.prec = 320
    thetas = [acb(arb(c.real.mid(), e), arb(c.imag.mid(), e)) for c, e in discs]
    assert len(thetas) == 10
    D = acb_poly([0, 0, 0, 0, 0, -1, 3, -3, 1])
    out = []
    for th in thetas:
        P = acb_poly([horner(c, th) for c in reversed(d['P'])])
        Q = acb_poly([horner(c, th) for c in reversed(d['Q'])])
        t0 = horner(d['t0'], th)
        N = P * P * P * P * P * Q
        assert abs(t0)>0
        fam = cm.Family(N, D*t0)
        g0,g1 = cm.branch_pair(fam)
        out.append((g0, g1, fam.segments))
    return out


def four_branch_central_keys():
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import verify_m23_hurwitz_certificate as H
    orbit, index = H.build_orbit(H.TUPLE)
    keys = []
    for st in orbit:
        t = H.apply_word(st, ((1, 1),))
        if H.permutation_order(H.compose(t[0], t[1])) != 15:
            continue
        a = [t[2][k] - 1 for k in range(1, 24)]
        b = [t[3][k] - 1 for k in range(1, 24)]
        five, two = (a, b) if perm_order(a) == 5 else (b, a)
        assert perm_order(five) == 5 and perm_order(two) == 2
        keys.append(cm.pair_key(five, two))
    return keys


def main():
    d = json.loads(DATA.read_text())
    G, ell = exact_checks(d)
    import sympy
    real_roots = sympy.Poly([int(c) for c in d['G']], sympy.Symbol('y')).count_roots()
    assert real_roots == 0 and G.degree()==10 and G.factor()[1]==[(G,1)]
    print('FIELD_POLY', d['G'], 'IRREDUCIBLE', len(flint.fmpq_poly([int(c) for c in reversed(d['G'])]).factor()[1]) == 1, 'TOTALLY_IMAGINARY True')
    print('EXACT_IDENTITY P^5*Q - t0*x^5*(x-1)^3 = S^2*T over K True; REDUCTION_PRIME', ell, 'SQUAREFREE_COPRIME True')
    mono = certified_monodromy(d)
    keys = []
    for g0, g1, segs in mono:
        ginf = cm.inverse(compose(g0, g1))
        assert sorted(Permutation(g0).cycle_structure.items()) == [(1, 3), (5, 4)]
        assert sorted(Permutation(g1).cycle_structure.items()) == [(1, 7), (2, 8)]
        assert sorted(Permutation(ginf).cycle_structure.items()) == [(3, 1), (5, 1), (15, 1)]
        assert generated_order([g0, g1]) == 10200960
        keys.append(cm.pair_key(g0, g1))
    assert len(set(keys)) == 10
    x, y = mono[0][0], mono[0][1]
    gens = [x, y]
    invol = conj_class(y, gens)
    assert len(invol) == 3795
    count = 0
    for z in invol:
        if perm_order(compose(x, z)) == 15 and generated_order([x, z]) == 10200960:
            count += 1
    assert count == 150
    central = four_branch_central_keys()
    assert len(central) == 50 and set(central) == set(keys)
    print('EMBEDDINGS', len(mono), 'CERTIFIED_SEGMENTS', sum(m[2] for m in mono), 'MONODROMY_ORDER 10200960 CYCLE_TYPES 5^4.1^3 2^8.1^7 15.5.3')
    print('GENERATING_CLASSES (5A,2A,15) TOTAL', count // 15, 'EMBEDDING_CLASSES_DISTINCT', len(set(keys)), 'FOUR_BRANCH_ORDER15_STATES', len(central), 'SAME_TEN_CLASSES True')
    print('ALL_ORDER15_BOUNDARY_COVER_CHECKS_PASS True')
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
