# Galois Covers of M23 over Q: A Positive-Dimensional Approach

Spencer Harkness Bromberg and Alexander Xavier Bromberg. Zenodo DOI 10.5281/zenodo.25380479; first version 10.5281/zenodo.22010546.

`paper/` holds the article as PDF and LaTeX source. The code is in `computations/`:

- `core/` (Python, C++): Nielsen classes, clutching, refinements, collision tails, the mixed boundary, its incidence covers and the ten-state cell.
- `arithmetic/` (Python, C++): real boundary, monodromy groups, reduced j-line, fiber algebras, and coefficient models.
- `rust/`: an independent verifier of the class sizes, factorization counts, the fixed-5A search and both braid components.
- `lean/`: Lean 4 proofs, checked by the kernel, of the genus, degree, permutation and polynomial identities; `replay/Audit.lean` lists their axioms.
- `gap/`: character-table counts, ATLAS class labels, monodromy groups, the mixed-boundary incidence actions, and the intrinsic marks over the 3A and 5A points.

## Verification

```bash
STRICT=1 bash RUN_ALL_CERTIFICATES.sh
python3 -B computations/test_revision.py
```

The runner works in a temporary copy, compares selected outputs with the recorded results and runs internal checks. It needs Python 3 with NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0 and python-flint 0.9.0, and g++ with C++20. PARI/GP, when installed, checks the intrinsic marks on the exact order-fifteen cover. `STRICT=1` also requires Rust (cargo), Lean 4.19 (lake) and GAP 4 with CTblLib and AtlasRep. Runtime depends on the continuation steps. `QUICK=1` skips the reduced j-line reconstructions.

## Focused arithmetic checks

Run from the release root with assertions enabled. The two monodromy programs each use two continuation methods. Both require agreement up to a single simultaneous relabeling of the two generators. The number of subdivisions is diagnostic and may change with precision or path.

```bash
sha256sum -c SHA256SUMS.txt
cd computations/arithmetic/code
python3 -B test_continuation.py
python3 -B check_cusp_actions.py | diff -u ../results/width_one_twists.txt -
python3 -B verify_m23_order15_boundary_cover.py
python3 -B verify_m23_width11_corner_descent.py
python3 -B verify_node_gluing.py | diff -u ../results/node_gluing.json -
cd ../harmonic/exclusion
bash replay.sh
```

The harmonic replay uses python3 on PATH. Activate the same environment for all steps. The Lean files prove selected identities. The analytic enclosures, continuation, and group computations are external to Lean.

## License

(c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Paper licensed under CC BY-NC 4.0; code licensed under PolyForm Noncommercial 1.0.0. Provided as is, without warranty of any kind; the authors accept no liability for any use.

Additional terms: [Legal Terms](https://spencerharknessbromberg.dad/legal)
