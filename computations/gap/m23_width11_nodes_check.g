# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
LoadPackage("atlasrep");
Read(Filename(DirectoryCurrent(), "m23_width11_nodes.g"));
G := Group(seed);;
find := AtlasProgram("M23", "find");; cls := AtlasProgram("M23", "classes");;
std := ResultOfBBoxProgram(find.program, G);; reps := ResultOfStraightLineProgram(cls.program, std);;
lab := function(x) local i;
  if x = () then return "1A"; fi;
  for i in [1..Length(reps)] do
    if Order(reps[i]) = Order(x) and IsConjugate(G, reps[i], x) then return cls.outputs[i]; fi;
  od;
  return fail;
end;;
nodeClass := List(nodes, l -> Set(List(l, lab)));
cuspData := List(cusps, l -> Collected(List(l, e -> [e[1], lab(e[2])])));
Print("WIDTH11_NODE_CLASSES ", nodeClass, "\n");
Print("WIDTH11_CUSP_DATA ", cuspData[1], "\n");
S := SymmetricGroup(23);;
mains := List(corners, c -> [c[2][1], c[2][3] * c[2][2]]);;
distinct := ForAll(Combinations([1..Length(mains)], 2), p -> RepresentativeAction(S, mains[p[1]], mains[p[2]], OnTuples) = fail);;
Print("WIDTH11_FIVE_CORNERS ", Collected(List(corners, c -> c[1])), " DISTINCT_MAIN_PIECES ", distinct, "\n");
ok := Size(G) = 10200960
  and Collected(List(corners, c -> c[1])) = [[1, 3], [2, 3], [3, 3], [4, 3]]
  and ForAll(corners, c -> IsOne(c[2][5] * c[2][4] * c[2][3] * c[2][2] * c[2][1]))
  and ForAll(corners, c -> Size(Group(c[2][1], c[2][3] * c[2][2])) = 10200960)
  and ForAll(corners, c -> lab(c[2][3] * c[2][2]) = "5A" and lab(c[2][1]) = "2A")
  and ForAll(corners, c -> lab(c[2][5] * c[2][4]) = nodeClass[c[1]][1])
  and distinct
  and ForAll(nodeClass, s -> Length(s) = 1)
  and Collected(List(nodeClass, s -> s[1])) = [["11A", 2], ["11B", 2]]
  and ForAll(pairs, p -> nodeClass[p[1]] <> nodeClass[p[2]])
  and Length(Set(cuspData)) = 1;
Print("ALL_GAP_WIDTH11_NODE_CHECKS_PASS ", ok, "\n");
if not ok then QuitGap(1); fi;
QuitGap(0);
