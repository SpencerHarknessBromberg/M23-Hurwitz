#!/usr/bin/env bash
# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export SYMPY_GROUND_TYPES=python
ROOT="$(cd "$(dirname "$0")" && pwd)"
PYTHON="${PYTHON:-python3}"
CXX="${CXX:-g++}"
"$PYTHON" -c 'import sys; sys.exit("Verification requires Python assertions") if not __debug__ else None'
case "${QUICK:-0}:${STRICT:-0}" in
  0:0|1:0) ;;
  0:1) for exe in cargo lake gap; do command -v "$exe" >/dev/null || { echo "Missing $exe" >&2; exit 1; }; done ;;
  *) echo "Use 0 or 1. STRICT=1 requires QUICK=0." >&2; exit 2 ;;
esac
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
cp -R "$ROOT/computations" "$TMP/computations"

CORE="$TMP/computations/core"
ARITH="$TMP/computations/arithmetic"
COMPARE="$ROOT/computations/compare_recorded_json.py"
compare_json() {
  "$PYTHON" -B "$COMPARE" "$1" "$2"
}

printf '%s\n' '[core] ordered Nielsen geometry'
cd "$CORE"
"$PYTHON" -B geometry_certificates/verify_m23_ordered_hurwitz.py --json "$TMP/ordered.json"
compare_json "$TMP/ordered.json" "$ROOT/computations/core/geometry_certificates/verify_m23_ordered_hurwitz.json"
"$PYTHON" -B geometry_certificates/verify_m23_nielsen_exhaustiveness.py --json "$TMP/exhaustiveness.json"
compare_json "$TMP/exhaustiveness.json" "$ROOT/computations/core/geometry_certificates/verify_m23_nielsen_exhaustiveness.json"
"$CXX" -O3 -std=c++20 geometry_certificates/m23_five_branch_clutching.cpp -o "$TMP/m23_five_branch"
"$TMP/m23_five_branch" | tee "$TMP/m23_five_branch_clutching.out"
"$PYTHON" -B geometry_certificates/build_m23_four_branch_equations.py
"$PYTHON" -B geometry_certificates/build_m23_five_branch_equations.py

for name in M23_four_branch_equations.json M23_five_branch_equations.json M23_four_branch_equations_summary.json; do
  compare_json "$CORE/geometry_certificates/$name" "$ROOT/computations/core/geometry_certificates/$name"
done
cmp "$TMP/m23_five_branch_clutching.out" "$ROOT/computations/core/geometry_certificates/m23_five_branch_clutching.out"
printf '%s\n' '[core] refinements, collision tails, and cyclic carriers'
"$PYTHON" -B base/m23_ten_2a_explicit.py
"$PYTHON" -B base/m23_huang_ten_2a.py
"$PYTHON" -B base/m23_huang_descent_involution.py
"$PYTHON" -B base/m23_huang_3a_split_descent.py
"$PYTHON" -B base/m23_orientation_exact.py > "$TMP/m23_orientation_exact.out"
cmp "$TMP/m23_orientation_exact.out" "$ROOT/computations/core/base/m23_orientation_exact.out"
"$PYTHON" -B base/m23_2a2a_to_2a_orbits.py
"$PYTHON" -B base/m23_common_component_certificate.py
"$PYTHON" -B m23_six_bridge_certificate.py
"$PYTHON" -B m23_beta5_finite_carrier_certificate.py | tee "$TMP/beta5.log"
"$PYTHON" -B m23_collision_tail_certificate.py
"$PYTHON" -B m23_beta10_belyi_tower.py
"$PYTHON" -B m23_five_pair_tail_certificate.py
"$PYTHON" -B m23_dual_conjugacy_collapse.py | tee "$TMP/dual_conjugacy.out"
"$PYTHON" -B m23_fixed_dual_fiber_certificate.py
"$PYTHON" -B m23_arithmetic_stabilization_certificate.py
"$PYTHON" -B m23_dual_two_fives_projector.py
"$PYTHON" -B m23_recursive_pullback_certificate.py \
  --clutching-log "$TMP/m23_five_branch_clutching.out" \
  --projector-json "$CORE/M23_DUAL_TWO_FIVES_PROJECTOR.json" \
  --dual-log "$TMP/dual_conjugacy.out" \
  --json "$TMP/recursive_pullback.json"
"$PYTHON" -B m23_comparison_morphism_certificate.py \
  --pullback-json "$TMP/recursive_pullback.json" \
  --beta5-log "$TMP/beta5.log" \
  --json "$TMP/comparison_morphism.json"
compare_json "$CORE/M23_DUAL_TWO_FIVES_PROJECTOR.json" "$ROOT/computations/core/M23_DUAL_TWO_FIVES_PROJECTOR.json"
compare_json "$TMP/recursive_pullback.json" "$ROOT/computations/core/M23_RECURSIVE_PULLBACK_CERTIFICATE.json"
compare_json "$TMP/comparison_morphism.json" "$ROOT/computations/core/M23_COMPARISON_MORPHISM_CERTIFICATE.json"
"$CXX" -O3 -std=c++20 m23_dual_two_fives_certificate.cpp -o "$TMP/m23_dual_two_fives"
"$TMP/m23_dual_two_fives"
"$CXX" -O3 -std=c++17 m23_ten_width11_completion_certificate.cpp -o "$TMP/m23_ten_width11_completion"
"$TMP/m23_ten_width11_completion" | tee "$TMP/m23_ten_width11_completion.out"
"$CXX" -O3 -std=c++17 width11_boundary_resolution/verify_m23_width11_boundary_resolution.cpp -o "$TMP/m23_width11_boundary_resolution"
"$TMP/m23_width11_boundary_resolution" > "$TMP/m23_width11_boundary_resolution.out"
cmp "$TMP/m23_width11_boundary_resolution.out" width11_boundary_resolution/verification.log
"$CXX" -O3 -std=c++20 m23_raw_dickson_separation_certificate.cpp -o "$TMP/m23_raw_dickson"
"$TMP/m23_raw_dickson"

printf '%s\n' '[arithmetic] target algebra and finite arithmetic checks'
cd "$ARITH"
"$PYTHON" -B code/verify_cover_fiber_activation.py --input data/b27_multiplication_input.json --output "$TMP/b27_activation.json"
compare_json "$TMP/b27_activation.json" "$ROOT/computations/arithmetic/results/M23_b27_cover_fiber_activation.json"
"$PYTHON" -B code/extract_rank_one_idempotent.py --expr 'Z^27-Z' --output "$TMP/b27_idempotent.json"
compare_json "$TMP/b27_idempotent.json" "$ROOT/computations/arithmetic/results/M23_b27_idempotent.json"
(cd code && "$PYTHON" -B build_r6_certificate.py) > "$TMP/r6.log"
compare_json "$ARITH/code/r6_exact_certificate.json" "$ROOT/computations/arithmetic/code/r6_exact_certificate.json"
(cd code && "$PYTHON" -B build_m23_universal_model.py) > "$TMP/universal_model.log"
cmp "$ARITH/data/M23_universal_equations.json" "$ROOT/computations/arithmetic/data/M23_universal_equations.json"
cmp "$ARITH/data/M23_universal_equations.txt" "$ROOT/computations/arithmetic/data/M23_universal_equations.txt"
cmp "$ARITH/data/BUILD_SUMMARY.json" "$ROOT/computations/arithmetic/data/BUILD_SUMMARY.json"
cmp "$TMP/universal_model.log" "$ROOT/computations/arithmetic/results/M23_universal_model.log"
"$CXX" -O3 -std=c++17 code/compute_color_diagonal_pairs.cpp -o "$TMP/color_diagonal"
"$TMP/color_diagonal" > "$TMP/color_diagonal.log"
"$CXX" -O3 -std=c++17 code/compute_point_push.cpp -o "$TMP/point_push"
"$TMP/point_push" > "$TMP/point_push.log"

"$PYTHON" -B code/verify_m23_strict_power_model.py --input data/orbit_certificate.json.gz --json "$TMP/strict_power.json"
compare_json "$TMP/strict_power.json" "$ROOT/computations/arithmetic/results/M23_strict_power_model.json"
PYTHONPATH=code "$PYTHON" -B code/verify_m23_hurwitz_certificate.py --json "$TMP/primary.json"
compare_json "$TMP/primary.json" "$ROOT/computations/arithmetic/results/M23_primary.json"
PYTHONPATH=code "$PYTHON" -B code/verify_m23_nielsen_exhaustiveness.py --json "$TMP/arithmetic_exhaustiveness.json"
compare_json "$TMP/arithmetic_exhaustiveness.json" "$ROOT/computations/arithmetic/results/M23_exhaustiveness.json"
PYTHONPATH=code "$PYTHON" -B code/verify_m23_real_boundary.py --json "$TMP/real_boundary.json"
compare_json "$TMP/real_boundary.json" "$ROOT/computations/arithmetic/results/M23_real_boundary.json"
PYTHONPATH=code "$PYTHON" -B code/verify_m23_monodromy_s980.py --json "$TMP/monodromy.json" --gap "$TMP/m23_braid_operators.g"
compare_json "$TMP/monodromy.json" "$ROOT/computations/arithmetic/results/M23_monodromy_s980.json"
cmp "$TMP/m23_braid_operators.g" "$ROOT/computations/gap/m23_braid_operators.g"
PYTHONPATH=code "$PYTHON" -B code/export_m23_width11_nodes.py --gap "$TMP/m23_width11_nodes.g"
cmp "$TMP/m23_width11_nodes.g" "$ROOT/computations/gap/m23_width11_nodes.g"
PYTHONPATH=code "$PYTHON" -B code/export_m23_width1_cusps.py --gap "$TMP/m23_width1_cusps.g"
cmp "$TMP/m23_width1_cusps.g" "$ROOT/computations/gap/m23_width1_cusps.g"
PYTHONPATH=code "$PYTHON" -B code/check_cusp_actions.py | tee "$TMP/width_one_twists.txt"
cmp "$TMP/width_one_twists.txt" "$ROOT/computations/arithmetic/results/width_one_twists.txt"
PYTHONPATH=code "$PYTHON" -B code/test_continuation.py
PYTHONPATH=code "$PYTHON" -B code/verify_m23_width11_corner_descent.py > "$TMP/width11_corner_descent.out"
grep -q "ALL_WIDTH11_CORNER_DESCENT_CHECKS_PASS True" "$TMP/width11_corner_descent.out"
PYTHONPATH=code "$PYTHON" -B code/verify_node_gluing.py > "$TMP/node_gluing.json"
compare_json "$TMP/node_gluing.json" "$ROOT/computations/arithmetic/results/node_gluing.json"
PYTHONPATH=code "$PYTHON" -B code/verify_m23_order15_boundary_cover.py > "$TMP/order15_boundary_cover.out"
grep -q "ALL_ORDER15_BOUNDARY_COVER_CHECKS_PASS True" "$TMP/order15_boundary_cover.out"
PYTHONPATH=code "$PYTHON" -B code/verify_m23_symmetric_fiber.py > "$TMP/symmetric_fiber.out"
for d in exclusion:replay.sh real30:verify.sh radical:replay.sh orientation:replay.sh; do
  (cd "$ROOT/computations/arithmetic/harmonic/${d%%:*}" && bash "${d##*:}" > "$TMP/harmonic_${d%%:*}.out" 2>&1)
  grep -q PASS "$TMP/harmonic_${d%%:*}.out"
done
grep -q "ALL_SYMMETRIC_FIBER_CHECKS_PASS True" "$TMP/symmetric_fiber.out"
if command -v gp >/dev/null 2>&1; then
  PYTHONPATH=code "$PYTHON" -B code/verify_m23_order15_marks.py > "$TMP/order15_marks.out"
  grep -q "ALL_ORDER15_MARKS_CHECKS_PASS True" "$TMP/order15_marks.out"
else
  printf '%s\n' '[pari] skipped (gp not installed)'
fi
"$PYTHON" -B code/verify_m23_twist_tolerant_boundary.py --input data/orbit_certificate.json.gz --json "$TMP/frame_free_transport.json"
compare_json "$TMP/frame_free_transport.json" "$ROOT/computations/arithmetic/results/M23_frame_free_transport.json"
PYTHONPATH=code "$PYTHON" -B code/verify_m23_five_branch_component.py --json "$TMP/five_branch_component.json"
compare_json "$TMP/five_branch_component.json" "$ROOT/computations/arithmetic/results/M23_five_branch_component.json"
PYTHONPATH=code "$PYTHON" -B code/verify_m23_trace_closure.py --json "$TMP/trace_closure.json"
compare_json "$TMP/trace_closure.json" "$ROOT/computations/arithmetic/results/M23_trace_closure.json"
PYTHONPATH=code "$PYTHON" -B code/verify_m23_rank3_harmonic_extension.py --json "$TMP/rank3_harmonic_extension.json"
compare_json "$TMP/rank3_harmonic_extension.json" "$ROOT/computations/arithmetic/results/M23_rank3_harmonic_extension.json"
PYTHONPATH=code "$PYTHON" -B code/verify_m23_order11_boundary.py --json "$TMP/order11_boundary.json"
compare_json "$TMP/order11_boundary.json" "$ROOT/computations/arithmetic/results/M23_order11_boundary_certificate.json"

if [[ "${QUICK:-0}" != "1" ]]; then
  printf '%s\n' '[heavy] reduced j-line reconstructions'
  cd "$CORE"
  "$PYTHON" -B geometry_certificates/verify_m23_reduced_jline.py --json "$TMP/reduced_jline.json"
  compare_json "$TMP/reduced_jline.json" "$ROOT/computations/core/geometry_certificates/verify_m23_reduced_jline.json"
  cd "$ARITH"
  PYTHONPATH=code "$PYTHON" -B code/construct_m23_reduced_jline.py --json "$TMP/arithmetic_reduced_jline.json"
  compare_json "$TMP/arithmetic_reduced_jline.json" "$ROOT/computations/arithmetic/results/M23_reduced_jline.json"
fi

printf '%s\n' '[integrity] embedded script hashes'
"$PYTHON" -B "$ROOT/computations/verify_embedded_script_hashes.py"

if command -v cargo >/dev/null 2>&1; then
  printf '%s\n' '[rust] independent group and braid-orbit verifier'
  (cd "$TMP/computations/rust" && cargo build --release --offline -q && ./target/release/m23_verify)
else
  printf '%s\n' '[rust] skipped (cargo not installed)'
fi

if command -v lake >/dev/null 2>&1; then
  printf '%s\n' '[lean] kernel-checked arithmetic, polynomial and permutation identities'
  (cd "$TMP/computations/lean" && lake build)
else
  printf '%s\n' '[lean] skipped (lake not installed)'
fi

if command -v gap >/dev/null 2>&1; then
  printf '%s\n' '[gap] character table, ATLAS class labels and monodromy'
  (cd "$TMP/computations/gap"
   for f in m23_character_counts.g m23_class_labels.g m23_monodromy.g m23_incidence.g m23_width11_nodes_check.g m23_width1_cusp_field_check.g m23_intrinsic_marks.g; do
     gap -q -T "$f" < /dev/null | tee "$TMP/$f.log"
     case "$f" in
       m23_character_counts.g) token="PASS True" ;;
       m23_class_labels.g) token="ALL_GAP_CLASS_LABEL_CHECKS_PASS true" ;;
       m23_monodromy.g) token="ALL_GAP_MONODROMY_CHECKS_PASS true" ;;
       m23_incidence.g) token="ALL_GAP_INCIDENCE_CHECKS_PASS true" ;;
       m23_width11_nodes_check.g) token="ALL_GAP_WIDTH11_NODE_CHECKS_PASS true" ;;
       m23_width1_cusp_field_check.g) token="ALL_GAP_WIDTH1_CUSP_FIELD_CHECKS_PASS true" ;;
       m23_intrinsic_marks.g) token="ALL_GAP_INTRINSIC_MARKS_CHECKS_PASS true" ;;
     esac
     grep -Fxq "$token" "$TMP/$f.log"
   done)
else
  printf '%s\n' '[gap] skipped (gap not installed)'
fi

"$PYTHON" -B "$ROOT/computations/check_descent.py"
"$PYTHON" -B "$ROOT/computations/test_revision.py"
printf 'REQUESTED_CHECKS_PASS QUICK=%s STRICT=%s\n' "${QUICK:-0}" "${STRICT:-0}"
