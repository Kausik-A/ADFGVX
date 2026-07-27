"""Fast exact arithmetic in the cyclotomic ring Z[zeta_n].

Elements are represented redundantly as integer coefficient vectors of length n
in the "group algebra" basis (1, z, z^2, ..., z^{n-1}) with z = exp(2*pi*i/n),
i.e. working modulo x^n - 1.  Canonical forms (for equality tests) are obtained
by polynomial remainder modulo the n-th cyclotomic polynomial Phi_n, which is
monic with integer coefficients, so the reduction is exact over Z.
"""

from functools import lru_cache

import sympy


@lru_cache(maxsize=None)
def cyclotomic_coeffs(n: int):
    """Integer coefficients of Phi_n(x), lowest degree first."""
    x = sympy.symbols("x")
    poly = sympy.Poly(sympy.cyclotomic_poly(n, x), x)
    return tuple(int(c) for c in reversed(poly.all_coeffs()))


def reduce_mod_cyclotomic(vec, n: int):
    """Reduce a length-n integer vector (coeffs of powers of zeta_n modulo
    x^n - 1) to the canonical basis 1, zeta, ..., zeta^{phi(n)-1}."""
    phi = cyclotomic_coeffs(n)
    deg = len(phi) - 1  # = euler_phi(n)
    r = list(vec)
    # Synthetic division: eliminate coefficients from the top down.
    for i in range(len(r) - 1, deg - 1, -1):
        c = r[i]
        if c:
            r[i] = 0
            # x^i = x^{i-deg} * (x^deg) and x^deg = -sum_{j<deg} phi[j] x^j (Phi monic)
            base = i - deg
            for j in range(deg):
                r[base + j] -= c * phi[j]
    return tuple(r[:deg])


def zeta_pow_vec(n: int, exponents):
    """Vector for sum of zeta_n^e over e in exponents (with multiplicity)."""
    v = [0] * n
    for e in exponents:
        v[e % n] += 1
    return v


def norm_of_root_sum(n: int, exponents):
    """Exact z*conj(z) for z = sum of zeta_n^e, e in exponents.

    Returns the canonical coefficient tuple of z*conj(z) in Z[zeta_n].
    z*conj(z) = sum_{s,t} zeta^{s-t} = autocorrelation of the exponent counts.
    """
    c = [0] * n
    for e in exponents:
        c[e % n] += 1
    corr = [0] * n
    for s in range(n):
        cs = c[s]
        if cs:
            for t in range(n):
                ct = c[t]
                if ct:
                    corr[(s - t) % n] += cs * ct
    return reduce_mod_cyclotomic(corr, n)


def integer_vec(n: int, value: int):
    """Canonical vector of a rational integer in Z[zeta_n]."""
    phi = cyclotomic_coeffs(n)
    deg = len(phi) - 1
    v = [0] * deg
    v[0] = value
    return tuple(v)


# ----------------------------------------------------------------- matrices

import numpy as _np


class CycMat:
    """6x6 matrix with entries zeta_N^e, stored as an integer exponent
    matrix.  Supports exact Hadamard and unbiasedness checks via integer
    cyclotomic arithmetic."""

    def __init__(self, N, exps):
        self.N = int(N)
        self.exps = _np.asarray(exps, dtype=_np.int64) % self.N
        assert self.exps.shape == (6, 6)

    def promote(self, M):
        """Return an equivalent CycMat over zeta_M (N | M)."""
        assert M % self.N == 0
        return CycMat(M, self.exps * (M // self.N))

    def to_sympy(self):
        import sympy
        q = sympy.Rational(1, self.N)
        return sympy.Matrix(6, 6, lambda i, j: sympy.exp(
            2 * sympy.pi * sympy.I * q * int(self.exps[i, j])))

    def to_numpy(self):
        return _np.exp(2j * _np.pi * self.exps / self.N)


def _vanishes(counts, N) -> bool:
    """counts: integer vector of length N; True iff sum_j counts[j] zeta_N^j = 0."""
    return all(c == 0 for c in reduce_mod_cyclotomic(list(counts), N))


def _diff_counts(u, v, N):
    """Count vector of zeta-exponent differences v - u (i.e. of conj(u_m) v_m)."""
    c = [0] * N
    for a, b in zip(u, v):
        c[(int(b) - int(a)) % N] += 1
    return c


def cyc_is_hadamard(H: "CycMat") -> bool:
    """Rows pairwise orthogonal (entries are unimodular by construction)."""
    N, E = H.N, H.exps
    for i in range(6):
        for j in range(i + 1, 6):
            if not _vanishes(_diff_counts(E[i], E[j], N), N):
                return False
    return True


def cyc_unbiased_pair(H1: "CycMat", H2: "CycMat") -> bool:
    """|(H1^dag H2)_{jl}|^2 = 6 for all j, l -- exact."""
    import math
    N = math.lcm(H1.N, H2.N)
    A, B = H1.promote(N), H2.promote(N)
    six = integer_vec(N, 6)
    for j in range(6):
        col_u = A.exps[:, j]
        for l in range(6):
            col_w = B.exps[:, l]
            # z = sum_m zeta^{w_m - u_m}; z*conj(z) via autocorrelation.
            c = _diff_counts(col_u, col_w, N)
            corr = [0] * N
            for s in range(N):
                if c[s]:
                    for t in range(N):
                        if c[t]:
                            corr[(s - t) % N] += c[s] * c[t]
            if reduce_mod_cyclotomic(corr, N) != six:
                return False
    return True
