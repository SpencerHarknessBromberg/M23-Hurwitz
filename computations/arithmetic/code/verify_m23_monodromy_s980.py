# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from __future__ import annotations
import argparse, importlib.util, json, sys
from math import gcd
from pathlib import Path

CODE = Path(__file__).resolve().parent
sys.path.insert(0, str(CODE))
spec = importlib.util.spec_from_file_location('rb', CODE / 'verify_m23_real_boundary.py')
rb = importlib.util.module_from_spec(spec); spec.loader.exec_module(rb)

def cycles(p):
    seen = [False] * len(p); out = []
    for i in range(len(p)):
        if not seen[i]:
            c = []; j = i
            while not seen[j]:
                seen[j] = True; c.append(j); j = p[j]
            out.append(c)
    return out

def sign(p):
    return 1 if sum(len(c) - 1 for c in cycles(p)) % 2 == 0 else -1

def transitive(gens, n):
    seen = {0}; stack = [0]
    while stack:
        x = stack.pop()
        for g in gens:
            if g[x] not in seen:
                seen.add(g[x]); stack.append(g[x])
    return len(seen) == n

def minimal_block(gens, n, x):
    parent = list(range(n))
    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]; v = parent[v]
        return v
    queue = [(0, x)]
    parent[find(x)] = find(0)
    while queue:
        a, b = queue.pop()
        for g in gens:
            ra, rb_ = find(g[a]), find(g[b])
            if ra != rb_:
                parent[rb_] = ra
                queue.append((g[a], g[b]))
    root = find(0)
    return sum(1 for v in range(n) if find(v) == root)

def primitive(gens, n):
    return all(minimal_block(gens, n, x) == n for x in range(1, n))

def is_prime(m):
    return m > 1 and all(m % d for d in range(2, int(m ** 0.5) + 1))

def compose(a, b):
    return tuple(b[a[i]] for i in range(len(a)))

def power(p, k):
    n = len(p); out = list(range(n))
    for c in cycles(p):
        L = len(c)
        for i, v in enumerate(c):
            out[v] = c[(i + k) % L]
    return tuple(out)

def jordan_witness(gens, n):
    words = [(g, str(i)) for i, g in enumerate(gens)]
    frontier = list(words)
    for _ in range(4):
        new = []
        for g, w in frontier:
            for h, v in words:
                new.append((compose(g, h), w + v))
        for g, w in new:
            lens = [len(c) for c in cycles(g)]
            for pr in sorted(set(lens)):
                if is_prime(pr) and pr <= n - 3 and lens.count(pr) == 1 and all(L % pr for L in lens if L != pr):
                    m = 1
                    for L in lens:
                        if L != pr:
                            m = m * L // gcd(m, L)
                    h = power(g, m)
                    hl = [len(c) for c in cycles(h) if len(c) > 1]
                    if hl == [pr]:
                        return w, pr
        frontier = new[:200]
    return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--json', type=Path, default=None)
    ap.add_argument('--gap', type=Path, default=None)
    args = ap.parse_args()
    orbit, index = rb.boundary.build_raw_ordered_orbit(rb.base.TUPLE)
    ops = [rb.boundary.build_operator(orbit, index, w) for w in (rb.base.B12, rb.base.B13, rb.base.B14)]
    n = len(orbit)
    b12, b13, b14 = ops
    inv, comp = rb.inverse_operator, rb.compose_operator
    sol = rb.solve_colored_intertwiner(ops, (inv(b12), comp(comp(b12, inv(b13)), inv(b12)), inv(b14)))
    conj = sol[0]
    w = jordan_witness(ops, n)
    res = {
        'degree': n,
        'geometric_generators_even': [sign(g) == 1 for g in ops],
        'complex_conjugation_odd': sign(conj) == -1,
        'transitive': transitive(ops, n),
        'primitive': primitive(ops, n),
        'jordan_prime_cycle_word': w[0] if w else None,
        'jordan_prime': w[1] if w else None,
    }
    res['geometric_monodromy'] = 'A_980' if (all(res['geometric_generators_even']) and res['transitive'] and res['primitive'] and w) else 'undetermined'
    res['arithmetic_monodromy'] = 'S_980' if (res['geometric_monodromy'] == 'A_980' and res['complex_conjugation_odd']) else 'undetermined'
    res['pass'] = res['arithmetic_monodromy'] == 'S_980'
    for k, v in res.items():
        print(k.upper(), v)
    if args.json:
        args.json.write_text(json.dumps(res, indent=2, sort_keys=True), encoding='utf-8')
    if args.gap:
        with args.gap.open('w', encoding='utf-8') as f:
            for name, p in (('b12', b12), ('b13', b13), ('b14', b14), ('conj', conj)):
                f.write(f"{name} := PermList([{','.join(str(v + 1) for v in p)}]);\n")
    return 0 if res['pass'] else 1

if __name__ == '__main__':
    raise SystemExit(main())
