# Radical descent on the five and fifteen

Proof.pdf gives the argument and Proof.tex its source. It extends the real30 folder. The two unmarked maps descend simultaneously. The quartic bridge joins opposite signs, and its distinguished end on the five determines the quadratic field of the marked cusp.

Run `bash replay.sh` with Python 3 and SymPy. The calculation uses exact polynomial arithmetic, the printed seed of Section 2 of the article and finite permutations. It uses Theorem 2.1 of the article for completeness of the ordered component. The code regenerates the orbit, identifies the two width-one cusps and tests every possible image of a single sheet under the equivariant projection. It requires no input archive. The local cusp and sheet numbers start at zero.

In certificate.json the three strings for each map factor its numerator, numerator minus denominator, and denominator after cancellation. In each cusp record, base denotes the bridge attachment on the five, tip the one on the fifteen, leaf the cubic leaf attachment, and other the remaining simple pole on the five. The projection is listed by sheet. The flag same is false precisely when the tip projects to the other pole. Neither sign has been arbitrarily assigned to an individual cusp number.
