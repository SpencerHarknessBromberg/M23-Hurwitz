# M23 • The 30 real covers at 2

These files use the seed of Section 2 of the article and its ordered Nielsen census (Theorem 2.1). It uses the target coordinate in which the two involution values are 0 and a, the order-three value is 1 and the order-five value is infinity. All indices here are zero-based and local. In particular 144 and 891 designate the two sheets of the width-one divisor over 1, without assigning the individual labels.

The files construct the 30 covers by monodromy, including their real structures, and give exact boundary component functions. Proof.md states the scope.

Run `bash verify.sh` with Python 3 and SymPy. The script checks hashes, regenerates outputs in a fresh directory and compares them. The run used Python and SymPy versions recorded in versions.txt.

- census.py and boundary.py implement the tuple and group calculations. certify.py builds the certificates. maps.py checks exact polynomial identities. frames.py implements descent.
- tuples.json lists every ordered branch tuple at 2. Permutations are arrays of images. orbit.csv lists the two positive loop actions, reflection, reflected swap and a shortest positive word from 144. A word acts left to right. The empty word is the starting sheet.
- real.json contains the 30 tuples, reflection intertwiners, paths and partners. In real.csv the four I columns count real sheets in the intervals starting with the interval before 0. The last four columns are dot-separated local degrees at real source points.
- trees.json records left and right sheet orbits and edges [left index, right index, node cycle]. The final lines of run.log give the return permutations.
- boundary0.csv, boundary1.csv and boundaryinf.csv record every cusp. The 0 file uses the original seed chamber. Its root labels are local to that chamber. The other two use the chamber at 2. Near and far refer to the adjacent pair used and its complement.
- The seed's generation and orbit size are checked. Exhaustiveness among all Nielsen components uses Theorem 2.1 of the article. No numerical recognition or height bound enters the count.
