# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import json
from pathlib import Path
import mpmath as mp
assert __debug__
mp.mp.dps = 1100
T = mp.mpf(10) ** 930
primes = [2, 3, 5, 7, 11, 23]
worst = mp.mpf(0)
total = 0
for folder, lab3, count in [('two', 1, 15), ('minus', 2, 26)]:
    files = sorted(Path(folder, 'deep').glob('*.json'))
    assert len(files) == count
    for file in files:
        d = json.loads(file.read_text())
        cs = d['cs']
        s = {int(k): v for k, v in d['s'].items()}
        x = [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in d['x']]
        poles = [i for i, (j, c) in enumerate(cs) if j in (lab3, 3) and i != s[3]]
        m = [len(cs[i][1]) * (1 if cs[i][0] == lab3 else -1) for i in poles]
        res = mp.mpf(0)
        for i in [i for i, (j, c) in enumerate(cs) if j not in (lab3, 3)]:
            v = x[48]
            for j, e in zip(poles, m):
                v *= (x[i] - x[j]) ** e
            res = max(res, abs(v - (cs[i][0] - lab3)))
        assert res < mp.mpf(10) ** -1000
        C = [x[k] for k, (i, c) in enumerate(cs) if i == lab3 and len(c) == 3]
        Q = [x[k] for k, (i, c) in enumerate(cs) if i == 3 and len(c) == 5 and k != s[3]]
        assert len(C) == 6 and len(Q) == 3
        num = mp.mpf(1)
        for u in C:
            for v in Q:
                num *= abs(u - v)
        dC = mp.mpf(1)
        for i in range(6):
            for k in range(i):
                dC *= abs(C[i] - C[k]) ** 2
        dQ = mp.mpf(1)
        for i in range(3):
            for k in range(i):
                dQ *= abs(Q[i] - Q[k]) ** 2
        logJ = 15 * mp.log(num) - 6 * mp.log(dC) - 15 * mp.log(dQ)
        logs = list(map(int, json.loads(Path(folder, 'certs', file.name).read_text())['logs']))
        vals = [mp.log(p) for p in primes] + [logJ]
        assert len(logs) == len(vals) == 7
        for k, v in zip(logs, vals):
            gap = abs(T * v - k)
            assert int(mp.floor(T * v)) == k
            worst = max(worst, gap)
        total += 1
print('INDEPENDENT_LOGS', total, 'classes;', 7*total, 'matching floors; maximum absolute gap (rounded)', mp.nstr(worst, 8))
