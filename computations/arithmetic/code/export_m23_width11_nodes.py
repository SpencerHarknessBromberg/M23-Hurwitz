# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import argparse, collections, importlib.util, sys
from pathlib import Path

CODE = Path(__file__).resolve().parent
sys.path.insert(0, str(CODE))
spec = importlib.util.spec_from_file_location('fb', CODE / 'verify_m23_five_branch_component.py')
fb = importlib.util.module_from_spec(spec); spec.loader.exec_module(fb)

def perm_gap(p):
    return 'PermList([' + ','.join(str(v + 1) for v in p) + '])'

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--gap', type=Path, required=True)
    args = ap.parse_args()
    start = fb.canonical(fb.SEED)
    raw = {start: fb.SEED}; order = [start]; queue = collections.deque([start])
    while queue:
        key = queue.popleft()
        for name in fb.GENERATOR_NAMES:
            u = fb.apply_generator(raw[key], name)
            c = fb.canonical(u)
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
    compid = {v: k for k, comp in enumerate(comps) for ci in comp for v in cycles[ci]}
    inv = fb.inv
    pairs = set()
    for v in compid:
        t = raw[order[v]]
        t = (inv(t[3]), inv(t[2]), inv(t[1]), inv(t[0]), inv(t[4]))
        for nm in ('q1', 'q2', 'q3'):
            t = fb.apply_generator(t, nm)
        pairs.add(tuple(sorted((compid[v], compid[idx[fb.canonical(t)]]))))
    lines = ['seed := [' + ','.join(perm_gap(g) for g in fb.SEED) + '];']
    nodes, cusps, corners = [], [], []
    for k, comp in enumerate(comps):
        nodes.append('[' + ','.join(perm_gap(fb.mul(raw[order[cycles[ci][0]]][3], raw[order[cycles[ci][0]]][4])) for ci in comp) + ']')
        done = set(); entries = []
        for ci in comp:
            if ci in done:
                continue
            length = 0; cj = ci
            while cj not in done:
                done.add(cj); length += 1; cj = cyc_of[q2[cycles[cj][0]]]
            t = raw[order[cycles[ci][0]]]
            entries.append('[%d,%s]' % (length, perm_gap(fb.mul(t[1], t[2]))))
            if length == 5:
                corners.append('[%d,[%s]]' % (k + 1, ','.join(perm_gap(g) for g in t)))
        cusps.append('[' + ','.join(entries) + ']')
    lines.append('nodes := [' + ','.join(nodes) + '];')
    lines.append('cusps := [' + ','.join(cusps) + '];')
    lines.append('corners := [' + ','.join(corners) + '];')
    lines.append('pairs := [' + ','.join('[%d,%d]' % (a + 1, b + 1) for a, b in sorted(pairs)) + '];')
    args.gap.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print('WIDTH11_COMPONENTS', [len(c) for c in comps], 'KAPPA11_PAIRS', sorted(pairs))
    return 0 if [len(c) for c in comps] == [66, 66, 66, 66] and sorted(pairs) == [(0, 2), (1, 3)] else 1

if __name__ == '__main__':
    raise SystemExit(main())
