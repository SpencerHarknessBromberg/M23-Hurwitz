# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from collections import deque
from random import Random
from sympy.combinatorics import Permutation, PermutationGroup
N=23

def I():return tuple(range(N))
def compose(p,q):return tuple(p[q[i]] for i in range(N))
def prod(seq):
 r=I()
 for x in seq:r=compose(r,x)
 return r
def inv(p):
 r=[0]*N
 for i,j in enumerate(p):r[j]=i
 return tuple(r)
def conj(h,p):return compose(compose(h,p),inv(h))
def cyc(*cycles):
 p=list(range(N))
 for C in cycles:
  C=[x-1 for x in C]
  for a,b in zip(C,C[1:]+C[:1]):p[a]=b
 return tuple(p)
def cyclestr(p):
 vis=[False]*N;o=[]
 for i in range(N):
  if not vis[i] and p[i]!=i:
   C=[];j=i
   while not vis[j]:vis[j]=True;C.append(j+1);j=p[j]
   o.append('('+','.join(map(str,C))+')')
  else:vis[i]=True
 return ''.join(o) or '()'
def sp(p):return Permutation(list(p))

a=cyc((1,2),(3,4),(7,8),(9,10),(13,14),(15,16),(19,20),(21,22))
b=cyc((1,16,11,3),(2,9,21,12),(4,5,8,23),(6,22,14,18),(13,20),(15,17))
g1=cyc((1,11),(2,23),(3,8),(4,16),(5,21),(7,20),(15,19),(18,22))
g2=cyc((1,2,11,10,16,9,6,3,23,19,20,14,21,17,4,8,22,5,18,15,13,7,12))
g3=cyc((1,2,3,4,10,11,12,7,19,18,8,6,9,16,17,21,22,5,14,20,13,15,23))
h=cyc((1,5),(2,22),(3,8),(7,20),(10,17),(11,21),(12,14),(18,23))
assert prod([g1,g2,g3])==I() and compose(h,h)==I()
q=deque([a]);cls={a};gens=[a,b,inv(a),inv(b)]
while q:
 x=q.popleft()
 for s in gens:
  y=conj(s,x)
  if y not in cls:cls.add(y);q.append(y)
L=list(cls); S=set(L)
print('2A class',len(L))
facts=[]; stable=[]
for x in L:
 y=compose(inv(x),g1)
 if y in S:
  facts.append((x,y))
  R=(conj(h,y),conj(h,x))
  if R==(x,y) or R==(y,x):stable.append(((x,y),R==(x,y)))
print('g1 2A2A facts',len(facts),'stable setwise',len(stable))
if stable:
 (p1,p2),ordered=stable[0]
else:
 raise SystemExit('no h-stable g1 split')
print('g1 split ordered_fixed',ordered,cyclestr(p1),cyclestr(p2))
rng=Random(230810)
found=None
for tries in range(1,500000):
 x1=L[rng.randrange(len(L))]; x2=L[rng.randrange(len(L))]; x3=L[rng.randrange(len(L))]
 P=prod([x1,x2,x3])
 x4=compose(inv(P),g2)
 if x4 in S:
  found=(x1,x2,x3,x4);break
print('g2 four-factor tries',tries,'found',found is not None)
assert found
A=list(found)
B=[conj(h,x) for x in reversed(A)]
assert prod(A)==g2 and prod(B)==g3
T=[p1,p2]+A+B
assert len(T)==10 and prod(T)==I()
H=PermutationGroup([sp(x) for x in T])
print('ten product one',prod(T)==I(),'group order',H.order(),'genus',18)
print('collapse',prod(T[:2])==g1,prod(T[2:6])==g2,prod(T[6:])==g3)
def sig(x):return conj(h,inv(x))
print('sigma g1 block', [T.index(sig(x)) if sig(x) in T else None for x in T[:2]])
for i,x in enumerate(T,1):print(f'H{i} = {cyclestr(x)}')
