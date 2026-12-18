# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from flint import acb_mat, acb_poly
def recover(C,Q,U,N,D,t):
 x=acb_poly([0,1]);h=(x*C)**3;k=Q**5;m=U**2
 cols=[(h*x**i)%m for i in range(5)]+[(-t*k*x**i)%m for i in range(4)]
 rhs=(-h*x**5)%m
 M=acb_mat([[c[i] for c in cols] for i in range(9)])
 assert abs(M.det())>0
 a=M.solve(acb_mat([[rhs[i]] for i in range(9)]))
 f=acb_poly([a[i,0] for i in range(5)]+[1])
 g=acb_poly([a[i,0] for i in range(5,9)])
 for p,deg in [(h*f-N,23),(k*g-D,18),((h*f-t*k*g)%m,15)]:
  for i in range(deg+1):
   assert p[i].contains(0) and abs(p[i])<1e-150
