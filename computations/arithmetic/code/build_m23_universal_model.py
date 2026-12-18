# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from __future__ import annotations
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / 'data'
OUT.mkdir(parents=True, exist_ok=True)
import hashlib, json
import sympy as sp

x, lam, a, b = sp.symbols('x lambda a b')

def conv(u, v):
    out = [sp.Integer(0)] * (len(u) + len(v) - 1)
    for i, ui in enumerate(u):
        for j, vj in enumerate(v):
            out[i+j] += ui * vj
    return out

def power(u, n):
    out = [sp.Integer(1)]
    for _ in range(n):
        out = conv(out, u)
    return out

def add(u, v, scale_v=1):
    n = max(len(u), len(v))
    return [(u[i] if i < len(u) else 0) + scale_v*(v[i] if i < len(v) else 0) for i in range(n)]

def deriv(u):
    return [sp.Integer(i+1)*u[i+1] for i in range(len(u)-1)]

def poly_string(coeffs):
    terms = [f'({sp.sstr(c)})*x^{i}' for i, c in enumerate(coeffs) if c != 0]
    return ' + '.join(terms) if terms else '0'

def sy(prefix, n):
    return list(sp.symbols(' '.join(f'{prefix}{i}' for i in range(n))))

A3 = sy('a', 5) + [0, 1]
A1 = sy('aa', 5) + [1]
Q5 = sy('q', 4) + [1]
Q1 = sy('r', 2) + [1]
B2 = sy('b', 8) + [1]
B1 = sy('s', 7) + [1]
C2 = sy('c', 8) + [1]
C1 = sy('t', 7) + [1]
forms = {'A3': A3, 'A1': A1, 'Q5': Q5, 'Q1': Q1, 'B2': B2, 'B1': B1, 'C2': C2, 'C1': C1}
variables = [v for f in forms.values() for v in f if isinstance(v, sp.Symbol)]
assert len(variables) == 46

p = conv(power(A3, 3), A1)
q = conv(power(Q5, 5), Q1)
Bfiber = conv(power(B2, 2), B1)
Cfiber = conv(power(C2, 2), C1)
assert (len(p), len(q), len(Bfiber), len(Cfiber)) == (24, 23, 24, 24)
E1 = add(add(p, q, -1), Bfiber, -1)
E2 = add(add(p, q, -lam), Cfiber, -1)
assert E1[23] == 0 and sp.expand(E2[23]) == 0
equations = E1[:23] + E2[:23]
assert len(equations) == 46

W = add(conv(deriv(p), q), conv(p, deriv(q)), -1)
while W and sp.expand(W[-1]) == 0:
    W.pop()
forced = conv(conv(conv(power(A3, 2), B2), C2), power(Q5, 4))
assert len(W) == 45 and len(forced) == 45 and sp.expand(W[-1]) == 1 and forced[-1] == 1

def compose_affine(coeffs):
    expr = sum(c * (a*x + b)**i for i, c in enumerate(coeffs))
    P = sp.Poly(sp.expand(expr), x)
    return [P.coeff_monomial(x**i) for i in range(len(coeffs))]
lead_ratio = sp.simplify(compose_affine([0]*23 + [1])[23] / compose_affine([0]*22 + [1])[22])
A3_shift = compose_affine(A3)
x5_coefficient = sp.factor(sp.expand(A3_shift[5] / A3_shift[6]))
gauge = {
    'leading_ratio_after_x_to_ax_plus_b': sp.sstr(lead_ratio),
    'A3_x5_coefficient_after_x_to_ax_plus_b': sp.sstr(x5_coefficient),
    'affine_stabilizer_trivial': bool(sp.solve([lead_ratio - 1, x5_coefficient], [a, b], dict=True) == [{a: 1, b: 0}]),
}
assert gauge['affine_stabilizer_trivial']

ledger = {
    'base_coordinate': 'lambda',
    'normalization': 'one unramified pole at x=infinity; p and q monic of degrees 23 and 22; A3 has zero x^5 coefficient',
    'coefficient_variable_count': 46,
    'equation_count': 46,
    'equation_blocks': {'p-q-B2^2*B1': 23, 'p-lambda*q-C2^2*C1': 23},
    'degrees': {k: len(v)-1 for k, v in {**forms, 'p': p, 'q': q}.items()},
    'variables': [str(v) for v in variables],
    'gauge': gauge,
    'normalized_solutions_per_generic_lambda_on_M23_component': 2940,
    'wronskian': 'p_x*q-p*q_x = A3^2*B2*C2*Q5^4',
}
payload = {**ledger,
    'forms_coefficients_low_to_high': {k: [sp.sstr(c) for c in v] for k, v in {**forms, 'p': p, 'q': q}.items()},
    'equations': [sp.sstr(e) for e in equations],
    'wronskian_coefficients': [sp.sstr(e) for e in W],
    'forced_wronskian_factor_coefficients': [sp.sstr(e) for e in forced]}

json_path = OUT / 'M23_universal_equations.json'
json_path.write_text(json.dumps(payload, indent=2), encoding='utf-8')
text_path = OUT / 'M23_universal_equations.txt'
with text_path.open('w', encoding='utf-8') as f:
    f.write('M23 UNIVERSAL COEFFICIENT MODEL\n' + '=' * 72 + '\n\n')
    for name in ['A3', 'A1', 'Q5', 'Q1', 'B2', 'B1', 'C2', 'C1']:
        f.write(f'{name}(x) = {poly_string(forms[name])}\n')
    f.write('\np(x)=A3(x)^3 A1(x)\nq(x)=Q5(x)^5 Q1(x)\n')
    f.write('\nE_0,...,E_22 = coefficients of p-q-B2^2 B1\n')
    for i, e in enumerate(equations[:23]): f.write(f'E{i:02d} = {sp.sstr(e)}\n')
    f.write('\nE_23,...,E_45 = coefficients of p-lambda*q-C2^2 C1\n')
    for i, e in enumerate(equations[23:], 23): f.write(f'E{i:02d} = {sp.sstr(e)}\n')
summary = OUT / 'BUILD_SUMMARY.json'
summary.write_text(json.dumps(ledger, indent=2), encoding='utf-8')
for path in [json_path, text_path, summary]:
    print(path.name, hashlib.sha256(path.read_bytes()).hexdigest())
print('PASS equation_count=46 variable_count=46 degrees=23,22 affine_stabilizer_trivial')
