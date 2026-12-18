# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from boundary import *
def maps(pair,src,dst):
 for image in dst:
  f={src[0]:image};todo=[src[0]]
  for x in todo:
   for g in pair:
    if g[x] not in f:todo.append(g[x]);f[g[x]]=g[f[x]]
  if all(f[g[x]]==g[f[x]] for x in src for g in pair):yield f
def run():
 L,M,paths,P,K=census(braid(seed,1))
 roots=[i for i,j in enumerate(P[1]) if i==j]
 assert roots==[144,891] and K[144]==891 and K[891]==144
 results={}
 for j in roots:
  t=L[j];u=t[1:3];v=t[3:]+t[:1];left,right=parts(u),parts(v)
  assert order(v)==60 and order(u)==12
  big,small=sorted(right,key=len)[-2:][::-1]
  assert (len(big),len(small))==(15,5)
  f,=maps(v,big,small)
  assert Counter(f.values())==Counter({k:3 for k in small})
  assert len(list(maps(v,small,small)))==1
  rot=transport(loop(t,1),t)
  assert mul(rot,mul(rot,rot))==I and all(rot[i]!=i and f[i]==f[rot[i]] for i in big)
  assert all(rot[i]==i for i in small)
  edges=cycles(product(u))
  def side(e,sets):return next(a for a in sets if set(e)<=set(a))
  def incident(a):return [e for e in edges if set(e)<=set(a)]
  bridge,=[a for a in left if set(a)&set(big) and set(a)&set(small)]
  assert len(bridge)==4
  base,=[e for e in incident(small) if set(e)<=set(bridge)]
  tip,=[e for e in incident(big) if set(e)<=set(bridge)]
  leaf,=[e for e in incident(big) if len(side(e,left))==3]
  assert len(base)==1 and len(tip)==len(leaf)==3
  assert [e for e in incident(big) if set(map(rot.__getitem__,e))==set(e)] in [[tip,leaf],[leaf,tip]]
  other,=[e for e in incident(small) if len(e)==1 and e!=base]
  assert len(side(other,left))==1
  def image(e):return sorted(set(f[k] for k in e))
  assert sorted([image(tip),image(leaf)])==sorted([base,other])
  results[j]=dict(projection=f,bridge=bridge,base=base,other=other,tip=tip,leaf=leaf,tipImage=image(tip),leafImage=image(leaf),same=image(tip)==base)
 return results
if __name__=='__main__':print(run())
