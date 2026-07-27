"""Exact and numerical verification of Hadamard / MUB conditions.

Conventions: we work with *unnormalized* Hadamard matrices H (unimodular
entries, H H^dagger = 6 I).  A basis is B = H/sqrt(6).  Two such bases are
mutually unbiased iff every entry g of H_1^dagger H_2 satisfies |g|^2 = 6.
This keeps all certificates inside number fields (no sqrt(6) needed).

Zero tests are certified: a fast high-precision numeric filter decides
"definitely nonzero" (with interval-style margin), and candidate zeros are
proved zero symbolically (expand/simplify, then sympy's .equals framework,
then minimal_polynomial as a last resort).
"""

import numpy as np
import sympy
from sympy import conjugate, expand

D = 6
_PREC = 60
_NONZERO_MARGIN = sympy.Float(10) ** (-30)


class InconclusiveZeroTest(Exception):
    pass


def _zero(expr) -> bool:
    """Certified zero test for expressions built from algebraic numbers."""
    val = sympy.Abs(expr).evalf(_PREC)
    if val.is_Number and val > _NONZERO_MARGIN:
        return False
    e = sympy.expand_complex(expand(expr))
    if e == 0:
        return True
    e = sympy.radsimp(e)
    if e == 0:
        return True
    e2 = sympy.simplify(e)
    if e2 == 0:
        return True
    res = e2.equals(0)
    if res is not None:
        return bool(res)
    mp = sympy.minimal_polynomial(e2, sympy.symbols("_t"))
    return mp == sympy.symbols("_t")


def is_hadamard_exact(H, verbose=False) -> bool:
    """H: 6x6 sympy Matrix; checks |h_ij| = 1 and H H^dagger = 6 I, exactly."""
    for i in range(D):
        for j in range(D):
            if not _zero(H[i, j] * conjugate(H[i, j]) - 1):
                if verbose:
                    print(f"  unimodularity fails at ({i},{j})")
                return False
    G = H * H.H
    for i in range(D):
        for j in range(D):
            target = D if i == j else 0
            if not _zero(G[i, j] - target):
                if verbose:
                    print(f"  orthogonality fails at ({i},{j})")
                return False
    return True


def is_unbiased_pair_exact(H1, H2) -> bool:
    """Bases H1/sqrt(6), H2/sqrt(6) mutually unbiased: |(H1^dag H2)_ij|^2 = 6."""
    G = H1.H * H2
    for i in range(D):
        for j in range(D):
            if not _zero(G[i, j] * conjugate(G[i, j]) - D):
                return False
    return True


def verify_mub_set_exact(mats, include_identity=True) -> bool:
    """mats: list of unnormalized Hadamards forming (with I) a claimed MUB set."""
    if include_identity:
        for H in mats:
            if not is_hadamard_exact(H):
                return False
    for a in range(len(mats)):
        for b in range(a + 1, len(mats)):
            if not is_unbiased_pair_exact(mats[a], mats[b]):
                return False
    return True


# ---------------------------------------------------------------- numerics

def to_numpy(H) -> np.ndarray:
    return np.array(sympy.matrix2numpy(H.evalf(20)), dtype=np.complex128)


def hadamard_defect(Hn: np.ndarray) -> float:
    unimod = np.max(np.abs(np.abs(Hn) - 1.0))
    orth = np.max(np.abs(Hn @ Hn.conj().T - D * np.eye(D)))
    return float(max(unimod, orth))


def unbiased_defect(H1n: np.ndarray, H2n: np.ndarray) -> float:
    G = H1n.conj().T @ H2n
    return float(np.max(np.abs(np.abs(G) ** 2 - D)))
