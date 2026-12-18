# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import argparse, collections, sys
from pathlib import Path
import sympy as sp
sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify_m23_hurwitz_certificate as H

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--gap', type=Path, required=True)
    args = ap.parse_args()
    orbit, index = H.build_orbit(H.TUPLE)
    op = H.build_operator(orbit, index, H.B13)
    hist = collections.Counter()
    seen = set()
    for i in range(len(op)):
        if i in seen:
            continue
        L = 1; j = op[i]; seen.add(i)
        while j != i:
            seen.add(j); j = op[j]; L += 1
        hist[L] += 1
    assert dict(hist) == {1: 2, 2: 21, 3: 16, 4: 41, 5: 46, 7: 38, 8: 12, 11: 12}
    fixed = [i for i in range(len(op)) if op[i] == i]
    w = sp.symbols('w')
    c, a, b = sp.Rational(50000, 27), sp.Rational(1, 4), sp.Rational(1, 10)
    d, e, g = sp.Rational(1, 5), sp.Rational(3, 50), sp.Rational(3, 20)
    assert sp.expand(c * w**3 * (w**2 + a * w + b) - 1 - c * (w**2 + d * w + e)**2 * (w - g)) == 0
    disc = sp.discriminant(w**2 + a * w + b, w)
    assert disc == sp.Rational(-27, 80) and sp.sqrt(disc * (-15)).is_rational
    gp = lambda p: 'PermList([' + ','.join(str(p[k]) for k in range(1, 24)) + '])'
    rows = []
    for i in fixed:
        t = H.apply_word(orbit[i], ((1, 1),))
        rows.append('[' + ','.join(gp(x) for x in t) + ']')
    op14 = H.build_operator(orbit, index, H.B14)
    hist14 = collections.Counter()
    seen = set()
    for i in range(len(op14)):
        if i in seen:
            continue
        L = 1; j = op14[i]; seen.add(i)
        while j != i:
            seen.add(j); j = op14[j]; L += 1
        hist14[L] += 1
    assert hist14 == hist
    fixed14 = [i for i in range(len(op14)) if op14[i] == i]
    rows14 = []
    for i in fixed14:
        t = H.apply_word(orbit[i], ((2, 1), (1, 1)))
        t = (t[2], t[3], t[0], t[1])
        rows14.append('[' + ','.join(gp(x) for x in t) + ']')
    op12 = H.build_operator(orbit, index, H.B12)
    fixed12 = [i for i in range(len(op12)) if op12[i] == i]
    assert len(fixed12) == 24
    rows12 = ['[' + ','.join(gp(x) for x in orbit[i]) + ']' for i in fixed12]
    u = sp.symbols('u')
    assert sp.expand((-u**2 + 228*u - 496)**3 - 1728*(u + 11)**5 + (u**2 + 4)*(u**2 + 522*u - 10004)**2) == 0
    assert sp.discriminant(u**2 + 4, u) == -16
    assert sp.discriminant(w**2 + d * w + e, w) == sp.Rational(-1, 5)
    args.gap.write_text('cusps := [' + ','.join(rows) + '];\ncuspsInf := [' + ','.join(rows14) + '];\ncuspsZero := [' + ','.join(rows12) + '];\n', encoding='utf-8')
    print('B13_WIDTHS', sorted(hist.items()), 'WIDTH_ONE_STATES', fixed)
    print('B14_WIDTHS', sorted(hist14.items()), 'WIDTH_ONE_STATES', fixed14)
    print('DEGREE5_TREE 50000/27*w^3*(w^2+w/4+1/10)-1 = 50000/27*(w^2+w/5+3/50)^2*(w-3/20) True')
    print('UNRAMIFIED_PAIR_DISCRIMINANT -27/80 SQUARE_CLASS -15')
    print('DEGREE6_ICOSAHEDRAL (-u^2+228u-496)^3-1728(u+11)^5 = -(u^2+4)(u^2+522u-10004)^2 True')
    print('ZERO_NODE_PAIRS SQUARE_CLASSES -1 -5 WIDTH_ONE_STATES', fixed12)
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
