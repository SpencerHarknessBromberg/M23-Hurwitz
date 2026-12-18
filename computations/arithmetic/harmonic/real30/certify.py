# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from boundary import *
import maps
assert __debug__
def dump(name,d):
 with open(name+'.json','w') as f:json.dump(d,f,separators=(',',':'))
def table(name,head,data):
 with open(name+'.csv','w') as f:
  w=csv.writer(f);w.writerow(head.split());w.writerows(data)
def fixed(p):return sum(i==j for i,j in enumerate(p))
def profiles(t,k):
 a=I;out=[];real=[]
 for g in t:
  h=mul(k,a)
  assert mul(h,h)==I
  out.append(fixed(h))
  real.append([len(c) for c in cycles(g) if h[c[0]] in c])
  a=mul(a,g)
 return out,real
def audit(label,L,p,i):
 d=boundary(L,p,i)
 table('boundary'+label,'root width node near_group far_group',d)
 assert all(x%2==0 and y%2==0 for _,_,_,x,y in d)
 full=Counter((w,n) for _,w,n,x,y in d if 10200960 in (x,y))
 assert full==({(3,6):140,(5,5):30} if label=='0' else {(5,15):10,(7,14):6,(11,11):12})
 print('boundary',label,'full (width,node)',sorted(full.items()),'bad cusp counts',[(p,sum(x*y%p==0 for _,_,_,x,y in d)) for p in (2,7,11,23)])
def tree(t):
 u=t[1:3];v=t[3:]+t[:1]
 left,right=parts(u),parts(v)
 assert sorted(map(len,left))==[1,3,3,4,4,4,4] and sorted(map(len,right))==[1,1,1,5,15]
 assert order(u)==12 and order(v)==60
 edges=[]
 for e in cycles(product(u)):
  a,b=[next(i for i,l in enumerate(z) if e[0] in l) for z in (left,right)]
  edges.append([a,b,e])
 assert len(edges)==len(left)+len(right)-1
 return dict(left=left,right=right,edges=edges)
assert order(seed[:3])==10200960
L,M,_,P,K=census(braid(seed,1))
A,B=P
audit('1',L,B,1);audit('inf',L,A,0)
T,_,_,Q,U=census(seed);audit('0',T,Q[0],0)
V=census(braid(seed,0))[-1]
assert list(map(fixed,[K,U,V]))==[30,26,26]
roots=[j for j in range(980) if B[j]==j]
assert roots==[144,891] and K[144]==891
dump('trees',{j:tree(L[j]) for j in roots})
paths={144:''};todo=[144]
for j in todo:
 for p,s in [(A,'A'),(B,'B')]:
  v=p[j]
  if v not in paths:paths[v]=paths[j]+s;todo.append(v)
assert len(paths)==980
R=[i for i in range(980) if K[i]==i]
S=[M[canon(swap(t))] for t in L]
assert all(S[S[j]]==j and S[K[j]]==K[S[j]] and S[A[S[B[j]]]]==j for j in range(980))
out=[];covers={}
for j,t in enumerate(L):
 assert product(t)==I
 assert sum(23-len(cycles(g)) for g in t)==44
 if j not in R:continue
 h=transport(conj(t),t)
 r,w=profiles(t,h)
 assert S[j]!=j and S[j] in R
 out.append([j,S[j],paths[j],*r,*['.'.join(map(str,sorted(a))) for a in w]])
 covers[j]=dict(branches=t,reflection=h,word=paths[j],partner=S[j])
table('real','id swap word I0 I1 I2 I3 real0 real1 real2 realInf',out)
table('orbit','id A B conjugation reflectedSwap path',[[j,A[j],B[j],K[j],S[j],paths[j]] for j in range(980)])
dump('real',covers);dump('tuples',L)
print('width one',roots,'real pairs',[(j,S[j]) for j in R if j<S[j]])
print('real profiles',Counter(tuple(a[3:7]) for a in out))
print('max path',max(map(len,paths.values())))
print('PASS')
for row in out:
 assert row[3:7]==[7]*4
 assert row[7:]==['1.1.1.2.2.2.2','1.1.1.3.3.3.3','1.1.1.2.2.2.2','1.1.1.5.5.5.5']
assert fixed(S)==0 or all(S[j]!=j for j in R)
for j,w in paths.items():
 v=144
 for c in w:v=(A if c=='A' else B)[v]
 assert v==j
print('PASS real branch profiles and rooted paths')
for j in roots:
 t=L[j];rot=transport(loop(t,1),t);g=tree(t)
 big=next(v for v in g['right'] if len(v)==15)
 assert mul(rot,mul(rot,rot))==I and all(rot[k]!=k for k in big)
 assert all(rot[k]==k for v in g['right'] if len(v)==5 for k in v)
 fixed_edges=[e for a,b,e in g['edges'] if g['right'][b]==big and sorted(rot[k] for k in e)==sorted(e)]
 assert len(fixed_edges)==2
 print('cusp',j,'twist identification',rot,'fixed degree-15 nodes',fixed_edges)
