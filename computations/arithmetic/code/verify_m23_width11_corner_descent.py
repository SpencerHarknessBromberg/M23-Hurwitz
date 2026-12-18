# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import collections, importlib.util, sys
from pathlib import Path
import sympy as sp
from flint import acb, arb, acb_poly, ctx

CODE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('fb', CODE / 'verify_m23_five_branch_component.py')
fb = importlib.util.module_from_spec(spec); spec.loader.exec_module(fb)
sys.path.insert(0, str(CODE))
import certified_monodromy as cm
mul, inv = fb.mul, fb.inv
ID = tuple(range(23))

def build():
    start = fb.canonical(fb.SEED)
    raw = {start: fb.SEED}; order = [start]; queue = collections.deque([start])
    while queue:
        key = queue.popleft()
        for name in fb.GENERATOR_NAMES:
            u = fb.apply_generator(raw[key], name); c = fb.canonical(u)
            if c not in raw:
                raw[c] = u; order.append(c); queue.append(c)
    idx = {k: i for i, k in enumerate(order)}
    op = lambda name: [idx[fb.canonical(fb.apply_generator(raw[k], name))] for k in order]
    q1, q2, q4 = op('q1'), op('q2'), op('q4sq')
    seen = set(); cyc_of = {}; cycles = []
    for i in range(len(order)):
        if i in seen:
            continue
        c = [i]; j = q4[i]
        while j != i:
            c.append(j); j = q4[j]
        seen.update(c)
        if len(c) == 11:
            for v in c:
                cyc_of[v] = len(cycles)
            cycles.append(c)
    parent = list(range(len(cycles)))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for ci, c in enumerate(cycles):
        for o in (q1, q2):
            parent[find(ci)] = find(cyc_of[o[c[0]]])
    groups = collections.defaultdict(list)
    for ci in range(len(cycles)):
        groups[find(ci)].append(ci)
    comps = sorted(groups.values(), key=lambda l: min(cycles[x][0] for x in l))
    corner_of = {}; corners = []
    for k, comp in enumerate(comps):
        for ci in comp:
            if ci in corner_of:
                continue
            members = []; cj = ci
            while cj not in members:
                members.append(cj); cj = cyc_of[q2[cycles[cj][0]]]
            cid = len(corners)
            for x in members:
                corner_of[x] = cid
            corners.append((k, len(members), raw[order[cycles[ci][0]]]))
    def locate(t):
        c = fb.canonical(tuple(t))
        s = idx.get(c)
        if s is None or s not in cyc_of:
            return None
        return corner_of[cyc_of[s]]
    return corners, locate

def closure(gens):
    group = {ID}; frontier = [ID]
    while frontier:
        nxt = []
        for x in frontier:
            for s in gens:
                y = mul(s, x)
                if y not in group:
                    group.add(y); nxt.append(y)
        frontier = nxt
    return group

def orbits(gens, n=23):
    seen = set(); out = []
    for s in range(n):
        if s in seen:
            continue
        o = {s}; st = [s]
        while st:
            x = st.pop()
            for g in gens:
                if g[x] not in o:
                    o.add(g[x]); st.append(g[x])
        seen |= o; out.append(sorted(o))
    return out

def pair_key(x, y):
    n = len(x); best = None
    gens = [x, y, [x.index(i) for i in range(n)], [y.index(i) for i in range(n)]]
    for root in range(n):
        lab = [None] * n; lab[root] = 0; nxt = 1; q = collections.deque([root])
        while q:
            v = q.popleft()
            for g in gens:
                w = g[v]
                if lab[w] is None:
                    lab[w] = nxt; nxt += 1; q.append(w)
        inv_lab = [0] * n
        for i, l in enumerate(lab):
            inv_lab[l] = i
        key = tuple(lab[x[inv_lab[i]]] for i in range(n)) + tuple(lab[y[inv_lab[i]]] for i in range(n))
        if best is None or key < best:
            best = key
    return best

def klein_exact():
    z = sp.symbols('z'); s = sp.sqrt(-11)
    out = []
    for om in ((1 + s) / 2, (1 - s) / 2):
        P3 = (z - (1 + om)) * (z**2 + (2 + om) * z - (1 - om))
        P1 = z**2 - 3 * z - 2 * om**2
        Q2 = (z - (1 - om)) * (z**3 - (1 + om) * z**2 - (1 + 2 * om) * z - 3 * (1 - om))
        Q1 = z**3 + 4 * z**2 + om**4 * z + 2 * (5 - 6 * om)
        assert sp.simplify(sp.expand(P3**3 * P1 - Q2**2 * Q1 + 1728)) == 0
        disc = sp.expand(sp.discriminant(sp.expand(P1), z))
        re_part = sp.nsimplify(sp.re(sp.expand(disc))); im_coef = sp.nsimplify(sp.im(sp.expand(disc)) / sp.sqrt(11))
        norm = re_part**2 + 11 * im_coef**2
        out.append((re_part, im_coef, norm))
    return out

def cycle_type(p):
    seen = set(); out = []
    for i in range(len(p)):
        if i in seen:
            continue
        L = 0; j = i
        while j not in seen:
            seen.add(j); j = p[j]; L += 1
        out.append(L)
    return sorted(out)

def klein_dessins():
    ctx.prec = 320
    res = []
    z = acb_poly([0, 1])
    for sign in (1, -1):
        om = (1 + sign * acb(0, arb(11).sqrt())) / 2
        P3 = (z - (1 + om)) * (z * z + (2 + om) * z - (1 - om))
        P1 = z * z - 3 * z - 2 * om * om
        fam = cm.Family((P3 * P3 * P3 * P1) * (acb(-1) / 1728), acb_poly([1]))
        s0,s1 = cm.branch_pair(fam)
        print("KLEIN_SEGMENTS",sign,fam.segments)
        assert cycle_type(s0) == [1, 1, 3, 3, 3] and cycle_type(s1) == [1, 1, 1, 2, 2, 2, 2]
        assert cycle_type(cm.inverse([s1[s0[i]] for i in range(11)])) == [11]
        res.append((s0, s1))
    return res

def main():
    exact = klein_exact()
    for re_part, im_coef, norm in exact:
        assert norm == 297 and not sp.sqrt(norm).is_integer
    print('KLEIN_IDENTITY P3^3*P1-Q2^2*Q1=-1728 over Q(sqrt(-11)) True')
    print('UNRAMIFIED_FACTOR_DISCRIMINANTS', [(str(r), str(i)) for r, i, _ in exact], 'NORM 297 NONSQUARE True')
    trees = klein_dessins()
    tree_keys = []
    for s0, s1 in trees:
        tree_keys.append(pair_key(s0, s1))
        tree_keys.append(pair_key([s0.index(i) for i in range(11)], s1))
    assert tree_keys[1] == tree_keys[2] and tree_keys[0] == tree_keys[3] and tree_keys[0] != tree_keys[1]
    from sympy.combinatorics import Permutation, PermutationGroup
    G=PermutationGroup([Permutation(list(g)) for g in fb.SEED])
    assert G.order()==10200960
    corners, locate = build()
    w3 = [c for c in corners if c[1] == 3]
    assert sorted(c[0] for c in w3) == [0, 1, 2, 3]
    conj = lambda p, h: mul(mul(h, p), inv(h))
    rule = {}; mover_tree = {}
    for comp, _, t in w3:
        home = locate(t)
        a, b, c = t[0], mul(t[1], t[2]), mul(t[3], t[4])
        GX = closure([a, b]); GY1 = closure([t[1], t[2]]); GY2 = closure([t[3], t[4]])
        assert len(GX) == 660 and len(GY1) == 6
        assert len(GY2)==660
        assert G.centralizer(Permutation(list(c))).order()==11
        assert all(G.contains(Permutation(list(g))) for g in t)
        assert sorted(map(len,orbits([t[3],t[4]])))==[1,11,11]
        for u,v in ((a,b),(t[3],t[4])):
            keys=[]
            for orbit in orbits([u,v]):
                if len(orbit)==1: continue
                pos={x:i for i,x in enumerate(orbit)}
                keys.append(pair_key([pos[v[x]] for x in orbit],[pos[u[x]] for x in orbit]))
            assert sorted(keys)==sorted(set(tree_keys))
        for group in (GX,GY2):
            powers={ID}
            x=c
            while x!=ID:
                powers.add(x)
                x=mul(c,x)
            assert len(powers)==11
            assert sum(conj(c,d) in powers for d in group)==55
            assert sum(conj(c,d)==c for d in group)==11
        assert sum(conj(b,d) in (b,inv(b)) for d in GX)==12
        big = [o for o in orbits([a, b]) if len(o) == 11]
        piece_tree = []
        for o in big:
            lab = {x: i for i, x in enumerate(o)}
            k = pair_key([lab[b[x]] for x in o], [lab[a[x]] for x in o])
            assert k in tree_keys
            piece_tree.append(tree_keys.index(k))
        assert sorted(piece_tree)==[0,1]
        fixb = [[x for x in o if b[x] == x] for o in big]
        rho = next(r for r in GY1 if conj(b, r) == inv(b))
        tw2 = ID
        table = set()
        for d in GX:
            bd = conj(b, d)
            if bd not in (b, inv(b)):
                continue
            tw = d if bd == b else mul(d, inv(rho))
            T = [a, conj(t[1], tw), conj(t[2], tw), conj(t[3], tw2), conj(t[4], tw2)]
            assert mul(mul(mul(mul(T[0], T[1]), T[2]), T[3]), T[4]) == ID
            dest = locate(T)
            assert dest is not None and corners[dest][1] == 3
            moved = dest != home
            if moved:
                assert corners[dest][0] in {0: [3], 3: [0], 1: [2], 2: [1]}[comp]
            table.add((tuple(d[f[0]] != f[0] for f in fixb), moved))
        movers = [j for j in range(2) if all(m == sw[j] for sw, m in table)]
        assert len(movers) == 1 and len(table) == 4
        rule[comp] = movers[0]
        mover_tree[comp] = piece_tree[movers[0]]
    assert mover_tree[0] == mover_tree[3] and mover_tree[1] == mover_tree[2] and mover_tree[0] != mover_tree[1]
    print('MOVER_TREES', mover_tree, 'SAME_CLASS_SAME_TREE True OPPOSITE_CLASS_CONJUGATE_TREE True')
    print('KLEIN_TREES CERTIFIED_LOOPS 2 CONJUGATE_TREES_MIRROR_DESSINS True DISTINCT True')
    print('WIDTH3_CORNERS_PER_COMPONENT 1 PIECES PSL2(11) S3 PSL2(11) KLEIN_TREES_MATCHED True')
    print('WIDTH3_CORNER_TWIST_RULE moved_iff_swap_on_orbit', rule)
    print('WIDTH11_COMPONENT_FIELD quadratic over Q(sqrt(-11)); same-class components conjugate over Q(sqrt(-11))')
    print('ALL_WIDTH11_CORNER_DESCENT_CHECKS_PASS True')
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
