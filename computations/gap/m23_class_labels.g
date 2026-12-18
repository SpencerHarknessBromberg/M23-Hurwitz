# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
LoadPackage("atlasrep");
LoadPackage("ctbllib");
find := AtlasProgram("M23", "find");
cls := AtlasProgram("M23", "classes");
names := cls.outputs;
Labeler := function(G)
  local std, reps;
  std := ResultOfBBoxProgram(find.program, G);
  reps := ResultOfStraightLineProgram(cls.program, std);
  return function(x)
    local i;
    for i in [1..Length(reps)] do
      if Order(reps[i]) = Order(x) and IsConjugate(G, reps[i], x) then return names[i]; fi;
    od;
    return fail;
  end;
end;
f := [ (1,7)(2,20)(4,11)(5,10)(6,18)(9,21)(16,23)(17,22),
       (1,20)(2,7)(5,10)(6,9)(8,14)(13,19)(17,22)(18,21),
       (1,21,2)(3,23,14)(4,16,18)(5,8,9)(6,12,22)(13,15,20),
       (2,6,22,12,21)(3,8,5,18,23)(4,9,14,16,11)(7,20,15,19,13) ];
F := Group(f);
labF := Labeler(F);
fourOK := Size(F) = 10200960 and Product(f) = () and List(f, labF) = ["2A","2A","3A","5A"];
Print("FOUR_BRANCH_TUPLE_CLASSES ", List(f, labF), " PRODUCT_ONE ", Product(f) = (), "\n");
hg1 := (1,11)(2,23)(3,8)(4,16)(5,21)(7,20)(15,19)(18,22);
hg2 := (1,2,3,4,10,11,12,7,19,18,8,6,9,16,17,21,22,5,14,20,13,15,23);
hg3 := (1,2,11,10,16,9,6,3,23,19,20,14,21,17,4,8,22,5,18,15,13,7,12);
H := Group(hg1, hg2, hg3);
labH := Labeler(H);
a2 := (1,2,15)(3,12,7)(4,8,18)(6,23,14)(9,10,16)(11,21,17);
b2 := (2,17,18)(3,6,7)(5,8,22)(9,14,11)(12,15,13)(19,20,23);
a3 := (1,9,16)(2,18,8)(3,7,22)(4,10,11)(5,13,19)(15,17,21);
b3 := (1,8,6)(2,22,19)(3,11,12)(5,14,20)(7,13,21)(15,23,16);
h  := (1,5)(2,22)(3,8)(7,20)(10,17)(11,21)(12,14)(18,23);
g2 := b2 * a2;;  g3 := b3 * a3;;
pubOK := hg1 * hg2 * hg3 = () and g2 = hg3 and g3 = hg2
         and List([hg1, g2, g3], labH) = ["2A","23A","23B"]
         and List([a2,b2,a3,b3], labH) = ["3A","3A","3A","3A"] and labH(h) = "2A"
         and h * hg1 = hg1 * h and h^-1 * g2^-1 * h = g3 and h^-1 * g3^-1 * h = g2;
Print("PUBLISHED_TRIPLE_RIGHT_ACTION_PRODUCT_ONE ", hg1 * hg2 * hg3 = (), "\n");
Print("PUBLISHED_TRIPLE_CLASSES ", List([hg1, hg2, hg3], labH), "\n");
Print("LEFT_COMPOSITION_TUPLE (g1,g2,g3) = (g1,g3pub,g2pub) CLASSES ", List([hg1, g2, g3], labH), "\n");
Print("REFINEMENT_CLASSES ", List([a2,b2,a3,b3], labH), " H_CLASS ", labH(h), "\n");
tbl := CharacterTable("M23");
cn := ClassNames(tbl, "ATLAS");
pos := s -> Position(cn, s);
cc := function(x, y, z) return ClassMultiplicationCoefficient(tbl, pos(x), pos(y), pos(z)); end;
counts := [ cc("3A","3A","23A"), cc("2A","2A","23A"), cc("2A","3A","23A"), cc("3A","3A","2A"), cc("2A","2A","2A") ];
Print("STRUCTURE_CONSTANTS 3A3A->23A ", counts[1], " 2A2A->23A ", counts[2], " 2A3A->23A ", counts[3],
      " 3A3A->2A ", counts[4], " 2A2A->2A ", counts[5], "\n");
ccOK := counts = [138, 0, 0, 2688, 98];
ok := fourOK and pubOK and ccOK;
Print("ALL_GAP_CLASS_LABEL_CHECKS_PASS ", ok, "\n");
if not ok then QuitGap(1); fi;
QuitGap(0);
