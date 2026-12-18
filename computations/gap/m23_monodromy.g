# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
dir := DirectoryCurrent();
Read(Filename(dir, "m23_braid_operators.g"));
geo := Group(b12, b13, b14);
ari := Group(b12, b13, b14, conj);
ok := IsNaturalAlternatingGroup(geo) and LargestMovedPoint(geo) = 980
      and IsNaturalSymmetricGroup(ari) and SignPerm(conj) = -1;
Print("GEOMETRIC_MONODROMY_ALTERNATING_980 ", IsNaturalAlternatingGroup(geo), "\n");
Print("ARITHMETIC_MONODROMY_SYMMETRIC_980 ", IsNaturalSymmetricGroup(ari), "\n");
Print("ALL_GAP_MONODROMY_CHECKS_PASS ", ok, "\n");
if not ok then QuitGap(1); fi;
QuitGap(0);
