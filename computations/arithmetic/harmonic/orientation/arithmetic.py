# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import json
from census import *
from sympy.combinatorics import Permutation,PermutationGroup
G=PermutationGroup([Permutation(list(g)) for g in seed])
assert G.order()==10200960
powers={3:Permutation(22)(0,20)(2,8)(3,17)(4,13)(5,21)(6,18)(7,22)(12,14),
5:Permutation(22)(1,8,21,3)(2,17,22,7)(5,15)(6,14,19,12)(9,16)(10,11,13,20)}
def normal(x):
 a=Permutation(list(x));n=int(a.order())
 C=G.centralizer(a);d=powers[n]
 assert G.contains(d) and a**2==a^d
 N=PermutationGroup(C.generators+[d])
 assert N.order()==C.order()*(n-1)
 def action(g,k):
  blocks=[set(v) for v in cycles(x) if len(v)==k]
  return Permutation([blocks.index({g(i) for i in v}) for v in blocks])
 result={}
 for k in [1,n]:
  assert all(action(g,k).signature()==1 for g in C.generators)
  assert action(d,k).signature()==-1
  H=PermutationGroup([action(g,k) for g in N.generators])
  result[k]=dict(image=int(H.order()),orbits=[sorted(v) for v in H.orbits()])
 if n==5:
  assert sorted(map(len,result[n]['orbits']))==[1,3]
  assert result[1]['image']==result[n]['image']==6
  tri=next(v for v in result[n]['orbits'] if len(v)==3)
  from itertools import permutations
  matched=[p for p in permutations(tri) if all(p[action(g,1)(j)]==action(g,5)(p[j]) for j in range(3) for g in N.generators)]
  assert len(matched)==1
  result['match']=matched[0]
 print('inertia',n,'centralizer',C.order(),'normalizer',N.order(),result)
 return result
def pairs(A,B):
 n=len(A);seen=bytearray(n*n);todo=[144*n+891];seen[todo[0]]=1
 for k in todo:
  i,j=divmod(k,n)
  for p in (A,B):
   v=p[i]*n+p[j]
   if not seen[v]:seen[v]=1;todo.append(v)
 assert len(todo)==n*(n-1)
 return len(todo)
if __name__=='__main__':
 assert __debug__
 results={str(k):normal(x) for k,x in zip((3,5),seed[2:])}
 L,M,_,(A,B),K=census(braid(seed,1))
 assert [j for j in range(980) if B[j]==j]==[144,891] and K[144]==891
 results['ordered_distinct_pairs']=pairs(A,B)
 print('orbit of ordered cusp labels',results['ordered_distinct_pairs'])
 real=[]
 for i,t in enumerate(L):
  if K[i]!=i:continue
  h=transport(conj(t),t);pre=I;profile=[]
  for g in t:
   v=mul(h,pre);cy=cycles(g)
   profile.append(sorted(len(c) for c in cy if v[c[0]] in c))
   pre=mul(pre,g)
  assert profile[1]==[1]*3+[3]*4 and profile[3]==[1]*3+[5]*4
  real.append(i)
 assert len(real)==30
 results['real']=real
 print('real profile checks',len(real))
 with open('arithmetic.json','w') as f:json.dump(results,f,indent=2)
