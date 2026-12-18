# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import json
from pathlib import Path
n=27
M=[[0 for _ in range(n)] for _ in range(n)]
for j in range(26):
    M[j+1][j]=1
M[1][26]=1
one=[1]+[0]*26
out={
  "label":"B27 exact finite-etale fixture Q[Z]/(Z^27-Z)",
  "basis":[f"Z^{i}" for i in range(n)],
  "unit_vector":one,
  "multiplication_matrix":M,
  "defining_relation":"Z^27-Z"
}
Path("b27_multiplication_input.json").write_text(json.dumps(out,indent=2)+"\n")
