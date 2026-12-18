# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
a:=PermList([2,4,9,7,11,13,15,16,12,17,14,3,10,5,1,8,18,6]);;
b:=PermList([3,5,10,6,12,4,8,2,11,1,13,7,16,15,17,18,14,9]);;
CheckM23:=function(test) if test<>true then Error("M23 incidence mismatch"); fi; end;;
G:=Group(a,b);; U:=Group(a^2,b^2);;
CheckM23(a*b*a=b*a*b and (a*b)^3=() and a*b*a*b*a*b=());
CheckM23(Size(G)=92897280 and Size(U)=46448640);
Zed:=Centralizer(SymmetricGroup(18),G);;
CheckM23(Size(Zed)=2 and IsSubgroup(G,Zed));
k:=First(Elements(Zed),z->z<>());;
pairs:=Orbits(Zed,[1..18]);;
CheckM23(Length(pairs)=9 and ForAll(pairs,q->Length(q)=2));
orbs:=List(Combinations(pairs,5),q->Union(q));;
sets:=List(orbs,s->[s]);;
flags:=Concatenation(List(orbs,s->List(s,i->[s,[i]])));;
quot:=Concatenation(List(orbs,s->List(Filtered(pairs,q->IsSubset(s,q)),q->[s,q])));;
spaces:=[List([1..18],i->[[i]]),sets,flags,quot];;
for n in [1..4] do
  space:=spaces[n];;
  ComputeGenus:=function(perms,domain)
    local gens,types,g;
    gens:=List(perms,q->Permutation(q,domain,OnTuplesSets));
    CheckM23(Product(gens)=() and IsTransitive(Group(gens),[1..Length(domain)]));
    types:=List(gens,q->CycleLengths(q,[1..Length(domain)]));
    g:=1+(Length(domain)-Sum(types,Length))/2;
    Print("DEGREE ",Length(domain)," GENUS ",g," PASSPORT ",List(types,Collected),"\n");
    return g;
  end;;
  CheckM23(ComputeGenus([a*b,a*b*a,b],space)=[0,4,59,27][n]);
  CheckM23(ComputeGenus([a^2,b^2,(a^2*b^2)^-1],space)=[1,46,481,241][n]);
od;
S:=Set(Filtered([1..18],i->Length(Orbit(Group(a),i))=5));;
H:=Stabilizer(G,S,OnSets);;
CheckM23(S in orbs and Size(H)=737280 and Size(Action(H,S))=3840);
CheckM23(Size(Action(H,Filtered(pairs,q->IsSubset(S,q)),OnSets))=120);
CheckM23(Binomial(9,5)=Length(orbs) and Binomial(8,4)=70);
M:=MathieuGroup(23);;
r:=First(List(ConjugacyClasses(M),Representative),x->Order(x)=5);;
N:=Normalizer(M,Group(r));;
I:=Filtered(Elements(N),x->Order(x)=2 and r^x=r^-1);;
CheckM23(Size(N)=60 and Size(Centralizer(M,r))=15 and Length(I)=5);
CheckM23(Set(Orbit(Group(r),I[1],OnPoints))=Set(I));
Print("NORMALIZER ",Size(N)," CENTRALIZER 15 INVERTERS ",Length(I)," SINGLE TWIST ORBIT\n");
Print("ALL_GAP_INCIDENCE_CHECKS_PASS true\n");
QUIT_GAP(0);
