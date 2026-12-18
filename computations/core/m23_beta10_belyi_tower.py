# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import sympy as sp

t, y = sp.symbols('t y')
b10 = 1 - (1 - t**2)**5
b5 = lambda v: 1 - (1 - v)**5
crit = sp.factor(sp.diff(b10, t))
crit_points = sorted(sp.solve(sp.diff(b10, t), t))
crit_values = sorted({b10.subs(t, c) for c in crit_points})
fixed = {c: b10.subs(t, c) for c in (0, 1, -1)}
compose = sp.expand(b5(t**2) - b10) == 0

def passport(expr, var):
    P = sp.Poly(sp.expand(expr), var)
    out = []
    for f, e in sp.factor_list(P.as_expr())[1]:
        out += [int(e)] * sp.Poly(f, var).degree()
    return sorted(out, reverse=True)

b10_2 = sp.expand(b10.subs(t, b10))
deg2 = sp.Poly(b10_2, t).degree()
p0 = passport(b10_2, t)
p1 = passport(b10_2 - 1, t)
crit2 = sp.Poly(sp.diff(b10_2, t), t)
crit2_roots = sp.factor_list(crit2.as_expr())[1]
crit2_values = set()
for f, e in crit2_roots:
    r = sp.Poly(f, t)
    rem0 = sp.rem(sp.Poly(b10_2, t), r)
    rem1 = sp.rem(sp.Poly(b10_2 - 1, t), r)
    crit2_values.add('0' if rem0.is_zero else ('1' if rem1.is_zero else 'other'))
ok = (crit_values == [0, 1] and fixed == {0: 0, 1: 1, -1: 1} and compose and deg2 == 100
      and sum(p0) == 100 and sum(p1) == 100 and crit2_values <= {'0', '1'}
      and (100 - len(p0)) + (100 - len(p1)) + 99 == 2 * 100 - 2)
print('BETA10_DERIVATIVE', crit)
print('BETA10_CRITICAL_VALUES', crit_values)
print('BETA10_FIXES_0_AND_1', fixed)
print('BETA10_EQUALS_BETA5_OF_T_SQUARED', compose)
print('BETA10_SECOND_ITERATE_DEGREE', deg2)
print('BETA10_SECOND_ITERATE_PASSPORT_OVER_0', p0)
print('BETA10_SECOND_ITERATE_PASSPORT_OVER_1', p1)
print('BETA10_SECOND_ITERATE_CRITICAL_VALUES', sorted(crit2_values))
print('BETA10_SECOND_ITERATE_RIEMANN_HURWITZ', (100 - len(p0)) + (100 - len(p1)) + 99, 'GENUS', 0)
print('ALL_BETA10_BELYI_TOWER_CHECKS_PASS', ok)
raise SystemExit(0 if ok else 1)
