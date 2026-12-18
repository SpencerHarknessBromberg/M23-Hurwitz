# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify_m23_hurwitz_certificate as H


def main():
    orbit, index = H.build_orbit(H.TUPLE)
    ok = len(orbit) == 980
    for s1, s2, e in itertools.product((1, -1), repeat=3):
        path = ((0, s1), (1, s2))
        back = ((1, -s2), (0, -s1))
        half = ((0, e), (1, e), (0, e))
        tau = H.build_operator(orbit, index, path + half + back)
        ok = ok and all(tau[tau[i]] == i and tau[i] != i for i in range(980))
    print("SYMMETRIC_FIBER_INVOLUTION_CYCLE_TYPE 2^490 PATH_CHOICES 8")
    print("ALL_SYMMETRIC_FIBER_CHECKS_PASS", ok)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
