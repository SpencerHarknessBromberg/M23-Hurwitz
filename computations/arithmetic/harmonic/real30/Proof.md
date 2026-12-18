# Width-one reconstruction and descent at the harmonic fibre

## Proposition 1. Real covers and the swap

The ordered component over 2 has 30 real geometric points in 15 free pairs under the rational target transformation z ↦ 2−z with the two equal labels exchanged. One member of each pair suffices for rationality testing. The complete list of pairs is in run.log.

**Proof.** Use permutations acting by composition from the right, so ab means a after b. Start with the printed tuple, changing the multiplication convention by inversion if required. Apply the middle Hurwitz move to order the branch points as 0,1,2,∞. The move on adjacent entries is (a,b) ↦ (aba⁻¹,a). Its square simultaneously conjugates the pair by ab. Use squares on slots 1,2 and 2,3 (one-based) as A and B. These represent the complementary collision at infinity and the collision at 1. They generate the pure four-point action modulo simultaneous conjugation.

Root at each possible sheet, label in breadth-first order using the ordered tuple and take the lexicographic minimum. Transitivity makes this a complete simultaneous-conjugacy invariant. The orbit has size 980 and genus-zero sources by total index 44. The two B-fixed classes are 144 and 891. Breadth-first traversal from 144 reaches all 980 in at most 15 positive moves. It gives a path to each class even though the unlooped branch from either cusp is nonreal.

For real branch points take successive prefixes p_i of the tuple, p_0=1. Reflection of the nested real loops inverts each prefix, hence the reflected entries are p_(i−1) p_i⁻¹. The induced permutation K inverts both A and B and exchanges the two B-fixed classes. For each fixed class the computation supplies h conjugating the reflected tuple back to the original. The sheet centralizer is trivial, as the root test also checks. Thus h²=1 and this is genuine real descent. On successive intervals the reflections are h p_i. Their products across a branch give its permutation. Equivalently, glue 23 copies of the upper half-sphere to 23 lower copies using these interval involutions and fill each cycle by its local power map. This constructs the real branched covers as Riemann surfaces. Every interval has seven fixed sheets. A cycle is a real point precisely when preserved setwise by the adjacent reflection. In particular all three simple poles are real. The other two chambers give 26 fixed classes each.

Reversing the finite order by the orientation-reversing map z ↦ 2−conjugate(z) reverses and inverts the first three entries and inverts the last, up to simultaneous conjugacy. This is the reflected swap S. On K-fixed classes it agrees with the holomorphic swap. The computation verifies that S commutes with K and pairs these classes without a fixed point. Since the holomorphic transformation is defined over Q, rationality is shared by both partners. No path word is a Galois transport certificate.

## Proposition 2. Exact boundary pieces

At either width-one cusp over 1, put X=1/(1−z), u=1−a and W=uX. The right component has values 0,1,∞ of types 5,2,node and the left has values 0,1,∞ of types node,2,3. Let b satisfy 8b²+11b+8=0 and put c=75b/8−775/64. The following maps realize the unmarked component types.

| Side | Copies | Function |
|---|---:|---|
| Left | 1 | t |
| Left | 2 | t³ |
| Left | 4 | (t−1)³(t−9)/(−64t) |
| Right | 3 | t |
| Right | 1 | f(t)=(t−1)⁵/[ct(t−b)³] |
| Right | 1 | f(t³) |

**Proof.** The two adjacent generators on the left and complementary pair on the right have orders of generated groups 12 and 60. The node has six triples and five singletons. The twelve components are connected by eleven edges, a tree by transitivity. The degree-four numerator minus denominator is (t²−6t−3)². For f the corresponding difference is

    (t²+4(1−b)t−b)² (t−11b/8−57/64).

The substitution t³ makes the two simple poles triple and each of the three other poles triple. The identities, coprimality and distinctness are checked in maps.py. Local indices exhaust Riemann–Hurwitz. The noncyclic triangle actions factor through the spherical groups A4 and A5 of types (2,3,3) and (2,3,5). The relevant stabilizers of indices 4, 5 and 15 are respectively C3, A4 and V4, each unique up to conjugacy in its group. This identifies the unmarked maps.

There is an additional marking constraint. The relabeling returning the B-twisted tuple centralizes the right pair. On its degree-15 orbit it has order three and no fixed sheet. The group of covering automorphisms there is N_A5(V4)/V4 of order three, realized by t ↦ ζ₃t. Its two fixed node points are therefore exactly 0 and ∞. The edge table identifies them as the cubic leaf and the quartic bridge leading to the degree-five piece. The three other node points rotate. This identifies the unordered attachment pair. Which exceptional point is which in a chosen algebraic chart still needs a consistent marking. The discriminant −135 gives Q(√−15) for b.

For local plumbing the target parameters obey (1/X)W=u. At an edge of index e take local roots r^e=1/X and s^e=W after absorbing units. Then rs=ζ_e v^(3/e) for v³=u. This gives the local smoothing charts with the cyclic identifications specified topologically by the tuple. Width one concerns the coarse branch. It does not turn the individual cubic root parameters into rational sections. At a=2 one has u=−1, outside any guaranteed small plumbing disc. The loop computation continues the classes, without claiming convergence of a local series there.

## Boundary limitation

Counting a cusp once if either piece has group order divisible by p gives the following exact totals.

| boundary | total | 2 | 7 | 11 | 23 |
|---|---:|---:|---:|---:|---:|
| 0 | 368 | 368 | 294 | 294 | 170 |
| 1 | 188 | 188 | 74 | 88 | 28 |
| ∞ | 188 | 188 | 74 | 88 | 28 |

The failure of a hypothesis at some cusps invalidates the all-pieces argument. It does not establish impossibility of every local argument. For a=2,−1,1/2 respectively the local parameters a, a−1, 1/a have 2-adic valuation one. The odd unit −15 is 1 modulo 8, hence a 2-adic square. The quadratic splitting test gives no exclusion.

## Proposition 3. An exact test for the remaining coefficient step

For a known algebraic cover in this fibre, put its three simple poles at 0,1,∞ in any order. Write N/D with D monic of degree 22 and N of degree 23. For each of the six source permutations of this triple, clear the degree-23 projective denominator and normalize D again. Encode the resulting coefficient vector v as L_v(T)=sum v_i T^i in descending numerator order followed by the denominator coefficients below its leading term. Form

    H(Y,T) = product over the six frames of (Y−L_v(T)).

The class is Q-rational if and only if H has rational coefficients.

**Proof.** Galois carries the distinguished divisor to that of the conjugate cover. A rational class therefore has a stable set of frames. Conversely, unique factorization in the polynomial ring over the algebraic closure recovers the unordered six vectors from H. Rational H forces each conjugate into this same orbit. This proves rationality of the moduli point. The trivial deck group makes the isomorphisms unique, hence they satisfy the descent cocycle. The descended genus-zero source has a rational divisor of degree three, the simple poles. Subtracting a degree-two anticanonical divisor gives a rational degree-one divisor class represented by a rational divisor, effective up to linear equivalence by Riemann–Roch. The source thus has a rational coordinate. Individual pole coordinates need not be rational.

In frames.py call passport(N,D,K) and test(N,D,K) with exact number-field inputs in the indicated frame. The passport checks multiplicities only. Identification with the intended tuple still requires a monodromy certificate. One irrational coefficient suffices to exclude a pair. A floating-point approximation cannot establish this criterion. The two degree-three control examples exercise conjugate pole labels and an irrational perturbation. The missing computation is exact interior N,D for one member of each pair, or an independent arithmetic specialization certificate. No pair has been excluded by this test here.
