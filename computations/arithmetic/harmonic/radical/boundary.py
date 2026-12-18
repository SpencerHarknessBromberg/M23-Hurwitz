# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from census import *
from sympy.combinatorics import Permutation,PermutationGroup
from math import lcm
def order(pair):
 return PermutationGroup([Permutation(list(g)) for g in pair]).order()
def parts(pair):
 out=[];seen=set()
 for i in I:
  if i in seen:continue
  a=[i];seen.add(i)
  for j in a:
   for g in pair:
    if g[j] not in seen:a.append(g[j]);seen.add(g[j])
  out.append(sorted(a))
 return out
def boundary(L,p,i):
 data=[]
 for cycle in orb(p):
  t=L[cycle[0]]
  a=t[i:i+2];b=t[i+2:]+t[:i]
  node=lcm(*map(len,cycles(product(a))))
  data.append((cycle[0],len(cycle),node,order(a),order(b)))
 return data
