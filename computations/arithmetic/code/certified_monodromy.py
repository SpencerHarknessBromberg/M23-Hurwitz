# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import collections
if not __debug__:
    raise RuntimeError("Certification requires Python assertions")

def disjoint(discs):
    return all(r>0 and all(abs(c-d)>r+e for d,e in discs[:i])
               for i,(c,r) in enumerate(discs))

from flint import acb, arb, acb_poly, ctx


def exact(z):
    z = acb(z)
    return acb(z.real.mid(), z.imag.mid())


def ub(z):
    return abs(acb(z)).upper()


def bigger(a, b):
    return a if a >= b else b


def taylor(p):
    out = [p]
    q = p
    for k in range(1, p.degree() + 1):
        q = q.derivative() * (acb(1) / k)
        out.append(q)
    return out


class Family:
    def __init__(self, A, B):
        self.A, self.B = A, B
        self.dA, self.dB = A.derivative(), B.derivative()
        self.n = A.degree()
        self.TA, self.TB = taylor(self.dA), taylor(self.dB)
        self.segments = 0
        assert self.n > B.degree()

    def f(self, x, t):
        return self.A(x) - t * self.B(x)

    def fx(self, x, t):
        return self.dA(x) - t * self.dB(x)

    def poly(self, t):
        return self.A - self.B * t

    def unique_root(self, c, rho, ta, tb):
        rho = arb(rho)
        tm = exact((ta + tb) / 2)
        y = exact(1 / self.fx(c, tm))
        fm = bigger(ub(self.f(c, ta)), ub(self.f(c, tb)))
        tmax = bigger(ub(ta), ub(tb))
        half = bigger(ub(tb - tm), ub(ta - tm))
        da = arb(0)
        db = arb(0)
        pw = arb(1)
        for k in range(1, max(len(self.TA), len(self.TB))):
            pw = pw * rho
            if k < len(self.TA):
                da += ub(self.TA[k](c)) * pw
            if k < len(self.TB):
                db += ub(self.TB[k](c)) * pw
        delta = da + tmax * db + half * ub(self.dB(c))
        yb = ub(y)
        lhs = yb * fm + (ub(1 - y * self.fx(c, tm)) + yb * delta) * rho
        return bool(lhs < rho)

    def newton(self, c, t):
        for _ in range(40):
            d = self.f(c, t) / self.fx(c, t)
            c = exact(c - d)
            if float(ub(d)) < 2.0 ** (-ctx.prec + 16) * (1 + float(ub(c))):
                break
        return c

    def seps(self, cs):
        return [min(float(abs(c - d).lower()) for j, d in enumerate(cs) if j != i) for i, c in enumerate(cs)]

    def tight(self, cs, t, shrink=40):
        out = []
        for c, sep in zip(cs, self.seps(cs)):
            eps = arb(sep) * arb(2) ** (-shrink)
            if not self.unique_root(c, eps, t, t):
                return None
            out.append((c, eps))
        return out if disjoint(out) else None

    def start(self, t, shrink=40):
        approx = acb_poly([exact(c) for c in self.poly(t).coeffs()])
        cs = [exact(z) for z in approx.roots()]
        assert len(cs) == self.n
        cs = [self.newton(c, t) for c in cs]
        small = self.tight(cs, t, shrink)
        assert small is not None
        return cs, small

    def step(self, cs, ta, tb):
        dt = ub(tb - ta)
        discs = []
        for c, sep in zip(cs, self.seps(cs)):
            move = float((dt * ub(self.B(c) / self.fx(c, ta))).upper())
            rho = min(sep / 3, 4 * move + sep * 2.0 ** -30)
            if not self.unique_root(c, rho, ta, tb):
                return None
            discs.append((c, arb(rho)))
        if not disjoint(discs): return None
        new = [self.newton(c, tb) for c in cs]
        small = self.tight(new, tb)
        if small is None:
            return None
        for (c, rho), (d, eps) in zip(discs, small):
            if not bool(ub(d - c) + eps < rho):
                return None
        self.segments += 1
        return new

    def walk(self, cs, ta, tb):
        s, h, t = 0.0, 1.0, ta
        while s < 1.0:
            h = min(h, 1.0 - s)
            s1 = 1.0 if s + h >= 1.0 else s + h
            t1 = tb if s1 == 1.0 else exact(ta + (tb - ta) * arb(s1))
            new = self.step(cs, t, t1)
            if new is None:
                h /= 2
                assert h > 2.0 ** -50
                continue
            cs, s, t = new, s1, t1
            h *= 2
        return cs

    def lift(self, cs, path):
        for ta, tb in zip(path, path[1:]):
            cs = self.walk(cs, ta, tb)
        return cs


def branch_pair(fam):
    base = acb(0.5)
    cs, init = fam.start(base)
    pair = []
    for center in (0,1):
        path = [center + (1-2*center)*acb(x,y)/2
                for x,y in [(1,0),(0,1),(-1,0),(0,-1),(1,0)]]
        end = fam.lift(cs[:],path)
        fin = fam.tight(end,base)
        assert fin is not None
        perm = []
        for c,eps in fin:
            hits = [j for j,(d,e) in enumerate(init) if not abs(c-d)>eps+e]
            assert len(hits)==1
            perm.append(hits[0])
        assert sorted(perm)==list(range(fam.n))
        pair.append(perm)
    from certified_loops import loops
    alternate = loops(fam.A,fam.B)
    k=pair_key(*pair)
    assert k is not None and k==pair_key(*alternate)
    return pair


def pair_key(x, y):
    n = len(x)
    best = None
    gens = [x, y, inverse(x), inverse(y)]
    for root in range(n):
        lab = [None] * n
        lab[root] = 0
        nxt = 1
        q = collections.deque([root])
        while q:
            v = q.popleft()
            for g in gens:
                w = g[v]
                if lab[w] is None:
                    lab[w] = nxt
                    nxt += 1
                    q.append(w)
        if None in lab:
            return None
        inv_lab = [0] * n
        for i, l in enumerate(lab):
            inv_lab[l] = i
        key = tuple(lab[x[inv_lab[i]]] for i in range(n)) + tuple(lab[y[inv_lab[i]]] for i in range(n))
        if best is None or key < best:
            best = key
    return best


def inverse(p):
    q = [0] * len(p)
    for i, v in enumerate(p):
        q[v] = i
    return q
