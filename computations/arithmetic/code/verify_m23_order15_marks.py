# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import json
import subprocess
import sys
import tempfile
from pathlib import Path

d = json.loads((Path(__file__).resolve().parents[1] / "data" / "M23_order15_boundary_cover.json").read_text())


def element(c):
    n = len(c)
    return "(" + "+".join(f"({v})*y^{n - 1 - i}" for i, v in enumerate(c)) + ")"


def poly(p):
    n = len(p)
    return "+".join(f"{element(c)}*x^{n - 1 - i}" for i, c in enumerate(p))


field = "+".join(f"({v})*y^{10 - i}" for i, v in enumerate(d["G"]))
script = f"""default(parisize,"1G");
G={field};
K=nfinit(G);
P=lift(subst({poly(d['P'])},y,Mod(y,G)));
Q=lift(subst({poly(d['Q'])},y,Mod(y,G)));
f=nffactor(K,P);
deg=vecsort(apply(poldegree,f[,1]~));
c=if(poldegree(f[1,1])==3,f[1,1],f[2,1]);
D=lift(poldisc(Q));
ok=(deg==[1,3])&&(#nffactor(K,Q)[,1]==1)&&nfeltissquare(K,D/5)&&!nfeltissquare(K,D)&&vecsort(apply(poldegree,nfcompositum(K,c/pollead(c),Q)))==[3,6];
print("P_FACTOR_DEGREES ",deg);
print("Q_DISCRIMINANT_CLASS_5 ",nfeltissquare(K,D/5));
print("CUBICS_ISOMORPHIC ",vecsort(apply(poldegree,nfcompositum(K,c/pollead(c),Q)))==[3,6]);
print("ALL_ORDER15_MARKS_CHECKS_PASS ",if(ok,"True","False"));
"""
with tempfile.NamedTemporaryFile("w", suffix=".gp", delete=False) as h:
    h.write(script)
out = subprocess.run(["gp", "-q", "-f", h.name], stdin=subprocess.DEVNULL, capture_output=True, text=True).stdout
Path(h.name).unlink()
sys.stdout.write(out)
sys.exit(0 if "ALL_ORDER15_MARKS_CHECKS_PASS True" in out else 1)
