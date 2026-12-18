# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from collections import Counter,deque
import json,csv
I=tuple(range(23))
def mul(a,b):return tuple(a[i] for i in b)
def inv(a):return tuple(a.index(i) for i in I)
def cycles(g):
 seen=set();out=[]
 for i in I:
  if i not in seen:
   l=[];j=i
   while j not in seen:seen.add(j);l.append(j);j=g[j]
   out.append(l)
 return out
def parse(s):
 a=list(I)
 for x in s.split(';'):
  l=[int(i)-1 for i in x.split()]
  for i,j in zip(l,l[1:]+l[:1]):a[i]=j
 return tuple(a)
seed=tuple(map(parse,['1 7;2 20;4 11;5 10;6 18;9 21;16 23;17 22','1 20;2 7;5 10;6 9;8 14;13 19;17 22;18 21','1 21 2;3 23 14;4 16 18;5 8 9;6 12 22;13 15 20','2 6 22 12 21;3 8 5 18 23;4 9 14 16 11;7 20 15 19 13']))
def product(t):
 a=I
 for x in t:a=mul(a,x)
 return a
if product(seed)!=I:seed=tuple(map(inv,seed))
assert product(seed)==I
def braid(t,i):
 a,b=t[i:i+2]
 return t[:i]+(mul(mul(a,b),inv(a)),a)+t[i+2:]
def loop(t,i):return braid(braid(t,i),i)
def rooted(t,r):
 l=[r];u=[-1]*23;u[r]=0
 for j in l:
  for h in t:
   k=h[j]
   if u[k]<0:u[k]=len(l);l.append(k)
 assert len(l)==23
 return tuple(tuple(u[h[j]] for j in l) for h in t),tuple(u)
def canon(t):return min(rooted(t,r)[0] for r in I)
def conj(t):
 a=I;l=[]
 for h in t:
  b=mul(a,h);l.append(mul(a,inv(b)));a=b
 return tuple(l)
def swap(t):return tuple(map(inv,t[:3][::-1]+t[3:]))
def transport(t,u):
 a=[v for r in I for z,v in [rooted(t,r)] if z==u]
 assert len(a)==1
 return a[0]
def orb(p):
 seen=set();out=[]
 for r in range(len(p)):
  if r in seen:continue
  l=[];j=r
  while j not in seen:seen.add(j);l.append(j);j=p[j]
  assert j==r;out.append(l)
 return out
def census(start):
 L=[canon(start)];M={L[0]:0};paths=[''];P=[[],[]]
 for j,t in enumerate(L):
  for i in range(2):
   u=canon(loop(t,i))
   if u not in M:M[u]=len(L);L.append(u);paths.append(paths[j]+str(i))
   P[i].append(M[u])
 assert len(L)==980
 K=[M[canon(conj(t))] for t in L]
 assert all(K[K[j]]==j for j in M.values())
 for p in P:
  assert all(K[p[K[p[j]]]]==j for j in range(980))
 print('real',sum(i==v for i,v in enumerate(K)),[Counter(map(len,orb(p))) for p in P])
 return L,M,paths,P,K
