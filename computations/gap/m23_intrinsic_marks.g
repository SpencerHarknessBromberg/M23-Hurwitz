# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
CheckMarks := function()
  local G, ok, spec, p, y, H, F, cyc, orbs, rest, pair, n, k, inv;
  G := MathieuGroup(23);
  ok := true;
  for spec in [[3, 360, [1, 5], 3, 3], [5, 60, [1, 3], 3, 3]] do
    p := spec[1];
    y := Representative(First(ConjugacyClasses(G), c -> Order(Representative(c)) = p));
    H := Normalizer(G, Subgroup(G, [y]));
    F := Filtered([1..23], i -> i ^ y = i);
    cyc := Set(Filtered(Cycles(y, [1..23]), c -> Length(c) > 1), Set);
    orbs := Orbits(H, cyc, OnSets);
    ok := ok and Size(H) = spec[2] and SortedList(List(orbs, Length)) = spec[3];
    rest := First(orbs, o -> Length(o) > 1);
    pair := List(F, f -> Filtered(rest, c -> ForAll(GeneratorsOfGroup(Stabilizer(H, f)), g -> OnSets(c, g) = c)));
    ok := ok and ForAll(pair, l -> Length(l) = 1) and Length(Set(pair)) = Length(F);
    for n in H do
      k := First([1..p-1], j -> y ^ n = y ^ j);
      ok := ok and SignPerm(RestrictedPerm(n, F)) = Legendre(k, p);
      ok := ok and ForAll([1..Length(F)], i -> OnSets(pair[i][1], n) = pair[Position(F, F[i] ^ n)][1]);
    od;
    inv := Filtered(H, n -> Order(n) = 2 and y ^ n = y ^ -1);
    ok := ok and Length(inv) > 0 and ForAll(inv, n -> Number(F, f -> f ^ n = f) = spec[4]
            and Number(cyc, c -> OnSets(c, n) = c) = spec[5] + 1);
    Print("MARKS ", p, " NORMALIZER ", Size(H), " CYCLE_ORBITS ", SortedList(List(orbs, Length)),
          " INVERTING_INVOLUTIONS ", Length(inv), "\n");
  od;
  if ok then Print("ALL_GAP_INTRINSIC_MARKS_CHECKS_PASS true\n"); else Print("FAIL\n"); fi;
end;;
CheckMarks();
QUIT;
