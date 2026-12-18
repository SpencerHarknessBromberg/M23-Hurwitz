# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
Read(Filename(DirectoryCurrent(), "m23_width1_cusps.g"));
CheckPair := function(cusps)
  local miss, S, same, ok, moved, k, t, a, b, c, d, n, GM, GB, o5, fx, NM, NB, CB, NMn, NBn, reps, x, y, z, u, sw;
  S := SymmetricGroup(23);
  same := function(v, w) return RepresentativeAction(S, v, w, OnTuples) <> fail; end;
  ok := Length(cusps) = 2;
  moved := 0; miss := 0;
  for k in [1, 2] do
    t := cusps[k]; a := t[1]; b := t[2]; c := t[3]; d := t[4]; n := a * b;
    ok := ok and IsOne(a * b * c * d);
    GM := Group(n, c); GB := Group(a, b);
    ok := ok and Size(GM) = 60 and Size(GB) = 12;
    o5 := First(Orbits(GM, [1..23]), o -> Length(o) = 5);
    fx := Filtered(o5, i -> i ^ n = i);
    ok := ok and Length(fx) = 2;
    NM := Normalizer(S, GM); NB := Normalizer(S, GB); CB := Centralizer(S, GB);
    NMn := Filtered(Elements(NM), x -> n ^ x in [n, n ^ -1]);
    NBn := Filtered(Elements(NB), x -> n ^ x in [n, n ^ -1]);
    reps := [];
    for y in NBn do
      if ForAll(reps, z -> not y * z ^ -1 in CB) then Add(reps, y); fi;
    od;
    for x in NMn do
      for y in reps do
        if n ^ x = n ^ y then
          z := y ^ -1 * x;
          u := [a ^ z, b ^ z, c, d];
          sw := fx[1] ^ x <> fx[1];
          if same(u, cusps[k]) then ok := ok and not sw;
          elif same(u, cusps[3 - k]) then ok := ok and sw; moved := moved + 1;
          else miss := miss + 1;
          fi;
        fi;
      od;
    od;
  od;
  return [ok and moved > 0 and miss = 0, moved];
end;;
CheckZero := function(cusps)
  local S, key, ok, classes, k, t, a, b, c, d, n, GM, GB, orbs, o5, o6, o10, f6, f10, two, NM, NB, CB, NMn, NBn, y0, x, z, img, s6, s10, r, tab;
  S := SymmetricGroup(23);
  key := function(v) local j; for j in [1..Length(cusps)] do if RepresentativeAction(S, v, cusps[j], OnTuples) <> fail then return j; fi; od; return 0; end;
  ok := Length(cusps) = 24;
  classes := [];
  for k in [1..Length(cusps)] do
    t := cusps[k]; a := t[1]; b := t[2]; c := t[3]; d := t[4]; n := a * b;
    GM := Group(n, c); GB := Group(a, b);
    orbs := Orbits(GM, [1..23]);
    ok := ok and IsOne(a * b * c * d) and Order(n) = 2 and Size(GM) = 60 and Size(GB) = 4
          and SortedList(List(orbs, Length)) = [1, 1, 5, 6, 10];
    o5 := First(orbs, o -> Length(o) = 5); o6 := First(orbs, o -> Length(o) = 6); o10 := First(orbs, o -> Length(o) = 10);
    f6 := Filtered(o6, i -> i ^ n = i); f10 := Filtered(o10, i -> i ^ n = i);
    two := Set(Filtered(Cycles(n, o5), l -> Length(l) = 2), Set);
    ok := ok and Length(f6) = 2 and Length(f10) = 2 and Length(two) = 2;
    NM := Normalizer(S, GM); NB := Normalizer(S, GB); CB := Centralizer(S, GB);
    NMn := Filtered(Elements(NM), e -> n ^ e = n);
    NBn := Filtered(Elements(NB), e -> n ^ e = n);
    ok := ok and ForAll(NBn, e -> (a ^ e = a and b ^ e = b) or (a ^ e = b and b ^ e = a));
    y0 := First(NBn, e -> a ^ e = a and b ^ e = b);
    tab := [[0, 0], [0, 0]];
    for x in NMn do
      z := y0 ^ -1 * x;
      r := key([a ^ z, b ^ z, c, d]);
      s6 := 1 + SignInt(AbsInt(Position(f6, f6[1] ^ x) - 1));
      s10 := 1 + SignInt(AbsInt(Position(f10, f10[1] ^ x) - 1));
      ok := ok and r > 0 and ((s10 = 2) = (OnSets(two[1], x) <> two[1]));
      if tab[s6][s10] = 0 then tab[s6][s10] := r; else ok := ok and tab[s6][s10] = r; fi;
    od;
    ok := ok and tab[1][1] = k and Length(Set(Flat(tab))) = 4;
    AddSet(classes, Set(Flat(tab)));
  od;
  return [ok and Length(classes) = 6, Length(classes)];
end;;
r1 := CheckPair(cusps);;
rInf := CheckPair(cuspsInf);;
rZero := CheckZero(cuspsZero);;
Print("WIDTH1_CUSP_TWISTS_MOVED ", r1[2], " ", rInf[2], " ZERO_CLASSES_OF_FOUR ", rZero[2], "\n");
Print("ALL_GAP_WIDTH1_CUSP_FIELD_CHECKS_PASS ", r1[1] and rInf[1] and rZero[1], "\n");
if not (r1[1] and rInf[1] and rZero[1]) then QuitGap(1); fi;
QuitGap(0);
