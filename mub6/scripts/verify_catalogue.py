"""Exact verification of the Hadamard catalogue and of the classical MUB
triple {I, F6, chirp-circulant} in dimension six.

Root-of-unity matrices are checked with exact integer cyclotomic arithmetic
(mub6.zeta); matrices with radical entries (C6, B6, M6) use certified sympy
zero tests; the X6 sample (nested cube roots) is checked numerically here and
handled exactly at the ideal level in the Groebner phase.
"""

import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from fractions import Fraction as Fr

import sympy
from sympy import I, Rational

from mub6 import catalogue as cat
from mub6 import checks
from mub6.zeta import cyc_is_hadamard, cyc_unbiased_pair


def report(name, fn):
    t0 = time.time()
    try:
        ok = fn()
    except Exception as exc:  # noqa: BLE001
        print(f"[FAIL] {name}: exception {exc!r}", flush=True)
        return False
    dt = time.time() - t0
    print(f"[{'ok' if ok else 'FAIL'}] {name}  ({dt:.1f}s)", flush=True)
    return ok


def main():
    results = []

    # --- exact integer-cyclotomic checks (root-of-unity entries)
    F6 = cat.F6_standard_exp()
    S6 = cat.S6_exp()
    Fab = cat.F6ab_exp(Fr(1, 5), Fr(1, 7))
    Dita = cat.dita_exp(Fr(1, 5), Fr(2, 7))
    chirp = cat.chirp_exp()
    results.append(report("F6 standard Hadamard (exact)", lambda: cyc_is_hadamard(F6)))
    results.append(report("S6 (Tao) Hadamard (exact)", lambda: cyc_is_hadamard(S6)))
    results.append(report("F6(1/5,1/7) Hadamard (exact)", lambda: cyc_is_hadamard(Fab)))
    results.append(report("Dita(1/5,2/7) Hadamard (exact)", lambda: cyc_is_hadamard(Dita)))
    results.append(report("chirp circulant Hadamard (exact)", lambda: cyc_is_hadamard(chirp)))
    results.append(report(
        "{I, F6, chirp} exact MUB triple",
        lambda: cyc_unbiased_pair(F6.promote(12), chirp)))

    # --- radical-entry matrices via certified sympy zero tests
    C6 = cat.C6_bjorck()
    yB = Rational(-3, 5) + Rational(4, 5) * I
    B6 = cat.B6(yB)
    xM = Rational(3, 5) + Rational(4, 5) * I
    M6 = cat.M6(xM)
    results.append(report("C6 (Bjorck circulant) Hadamard (exact)",
                          lambda: checks.is_hadamard_exact(C6)))
    results.append(report("B6(y=(-3+4i)/5) Hadamard (exact)",
                          lambda: checks.is_hadamard_exact(B6)))
    results.append(report("M6(x=(3+4i)/5) Hadamard (exact)",
                          lambda: checks.is_hadamard_exact(M6)))

    # --- X6 sample: numeric sanity (exact treatment is ideal-theoretic later)
    z = Rational(1, 2) + sympy.sqrt(3) / 2 * I
    X6 = cat.x6_point_from_a(sympy.Integer(1), z, sympy.conjugate(z))
    results.append(report(
        "X6 two-circulant sample Hadamard (numeric 1e-12)",
        lambda: checks.hadamard_defect(checks.to_numpy(X6)) < 1e-12))

    print("ALL OK" if all(results) else "SOME FAILED", flush=True)
    return 0 if all(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
