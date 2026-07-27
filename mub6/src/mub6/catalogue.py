"""Exact 6x6 complex Hadamard matrices (unnormalized: unimodular entries,
H H^dagger = 6 I), following the families listed in Sec. 7.1 of
"Mutually Unbiased Bases in Composite Dimensions -- A Review" (Quantum, 2026).

All constructors return sympy Matrices with exact algebraic entries.
"""

import sympy
from sympy import I, Matrix, Rational, sqrt, conjugate


def e2pi(q):
    """exp(2 pi i q) for rational q, as an exact sympy expression."""
    return sympy.exp(2 * sympy.pi * I * q)


OMEGA = e2pi(Rational(1, 3))  # primitive third root of unity
W6 = e2pi(Rational(1, 6))


def F6_standard():
    """Standard DFT matrix (unnormalized)."""
    return Matrix(6, 6, lambda j, k: W6 ** (j * k))


def F6(a=Rational(0), b=Rational(0)):
    """Two-parameter (dephased) Fourier family F6(a,b), Eq. (7.15) of the review."""
    x = e2pi(a)
    y = e2pi(b)
    w = OMEGA
    rows = [
        [1, 1, 1, 1, 1, 1],
        [1, -w**2 * x, w, -x, w**2, -w * x],
        [1, w * y, w**2, y, w, w**2 * y],
        [1, -1, 1, -1, 1, -1],
        [1, w**2 * x, w, x, w**2, w * x],
        [1, -w * y, w**2, -y, w, -w**2 * y],
    ]
    return Matrix(rows)


def S6():
    """Tao's spectral matrix (isolated), Eq. (7.1) of the review; BH(6,3)."""
    w = OMEGA
    rows = [
        [1, 1, 1, 1, 1, 1],
        [1, 1, w, w, w**2, w**2],
        [1, w, 1, w**2, w**2, w],
        [1, w, w**2, 1, w, w**2],
        [1, w**2, w**2, w, 1, w],
        [1, w**2, w, w**2, w, 1],
    ]
    return Matrix(rows)


def F3():
    w = OMEGA
    return Matrix([[1, 1, 1], [1, w, w**2], [1, w**2, w]])


def dita_block(z1, z2):
    """Dita-type Hadamard [[F3, Z F3], [F3, -Z F3]], Z = diag(1, z1, z2).

    The one-parameter catalogue family D6(c) is (equivalent to) a slice of this
    two-parameter affine set; D6(0) corresponds to z1 = z2 = 1 up to equivalence.
    """
    Z = sympy.diag(1, z1, z2)
    A = F3()
    top = A.row_join(Z * A)
    bot = A.row_join(-Z * A)
    return top.col_join(bot)


def bjorck_a():
    """Bjorck's number a: unimodular, degree 4 over Q."""
    return (1 - sqrt(3)) / 2 + I * sqrt(sqrt(3) / 2)


def C6_bjorck():
    """Bjorck's circulant Hadamard: circulant matrix of the biunimodular
    sequence x = (1, i/a, -1/a, -i, -a, i a), review Eq. (7.18)."""
    a = bjorck_a()
    x = [1, I / a, -1 / a, -I, -a, I * a]
    return Matrix(6, 6, lambda j, k: x[(k - j) % 6])


def chirp_circulant():
    """Circulant chirp C_{jk} = gamma^{(j-k)^2}, gamma = zeta_12.
    Forms the classical MUB triple {I, F6_standard, chirp} in d = 6."""
    g = e2pi(Rational(1, 12))
    return Matrix(6, 6, lambda j, k: g ** ((j - k) ** 2))


def B6(y):
    """Beauchamp-Nicoara self-adjoint family B6(theta) with y = exp(i theta),
    valid for cos(theta) <= (sqrt(3)-1)/2.  Entries follow Thm 2.1 of
    Beauchamp & Nicoara, Lin. Alg. Appl. 428 (2008)."""
    r = sqrt(2) * sqrt(1 + 2 * y + 2 * y**3 + y**4)
    x = ((1 + 2 * y + y**2) - r) / (1 + 2 * y - y**2)
    t = ((1 + 2 * y + y**2) - r) / (-1 + 2 * y + y**2)
    z = (1 + 2 * y - y**2) / (y * (-1 + 2 * y + y**2))
    xb, yb, zb, tb = (conjugate(v) for v in (x, y, z, t))
    rows = [
        [1, 1, 1, 1, 1, 1],
        [1, -1, xb, -y, -xb, y],
        [1, x, -1, t, -t, -x],
        [1, -yb, tb, -1, yb, -tb],
        [1, -x, -tb, y, 1, zb],
        [1, yb, -xb, -t, z, 1],
    ]
    return Matrix(rows)


def M6(x):
    """Matolcsi-Szollosi symmetric family M6(x), x = exp(i t), x != +-i.
    Formulas (61), (64)-(68), (72)-(73) of arXiv:math/0702043."""
    def unimodular_pair(s):
        # returns the two unimodular numbers u with u + conj(u)*? .. actually:
        # given s with 0 < |s| < 4, the pair (u1, u2) unimodular with u1 + u2 = s/2? No:
        # the paper's rule (1): decompose s = u1 + u2 with |u1| = |u2| = 1.
        mod = sqrt(sympy.expand_complex(s * conjugate(s)))
        u1 = s / 4 - I * (s * sqrt(16 - mod**2)) / (4 * mod)
        u2 = s / 4 + I * (s * sqrt(16 - mod**2)) / (4 * mod)
        return u1, u2

    s1 = x**2 - 2 * x - 1
    a, d = unimodular_pair(s1)
    s2 = -(1 + x**2)
    b, c = unimodular_pair(s2)
    s3 = x**2 + 2 * x - 1
    q, p = unimodular_pair(s3)
    rows = [
        [1, 1, 1, 1, 1, 1],
        [1, -1, x, x, -x, -x],
        [1, x, d, a, b, c],
        [1, x, a, d, c, b],
        [1, -x, b, c, p, q],
        [1, -x, c, b, q, p],
    ]
    return Matrix(rows)


def circulant3(a, b, c):
    return Matrix([[a, b, c], [c, a, b], [b, c, a]])


def two_circulant(A, B):
    """Szollosi X6 structural form: H = [[A, B], [B^dag, -A^dag]] with A, B
    unimodular 3x3 circulants.  H is Hadamard iff for each third root of
    unity eps: |A_hat(eps)|^2 + |B_hat(eps)|^2 = 6, where
    A_hat(eps) = a + b*eps + c*eps^2 (circulant symbol).
    (Circulants commute, which kills the off-diagonal Gram blocks.)"""
    top = A.row_join(B)
    bot = (B.H).row_join(-(A.H))
    return top.col_join(bot)


def x6_point_from_a(a, b, c):
    """Construct an exact member of the Szollosi family X6 given exact
    unimodular (a, b, c) for the first circulant A = circ(a,b,c).

    Let m_k = |A_hat(w^k)|^2 and n_k = 6 - m_k (all required > 0).  The second
    circulant B = circ(d,e,f) has Fourier data u_k with |u_k|^2 = n_k and the
    closure condition  u0*conj(u1) + u1*conj(u2) + conj(u0)*u2 = 0.  Writing
    u0*conj(u1) = L0 psi0, u1*conj(u2) = L1 psi1, conj(u0)*u2 = L2 psi2 with
    L0 = sqrt(n0 n1), L1 = sqrt(n1 n2), L2 = sqrt(n0 n2), the psi_j form a
    closed triangle with |psi_j| = 1 and must satisfy psi0 psi1 psi2 = 1
    (their product equals n0 n1 n2 / (L0 L1 L2) = 1).  We solve the triangle
    with the cosine rule and renormalize by a cube root of the product.
    """
    w = OMEGA
    n = []
    for k in range(3):
        eps = w**k
        s = a + b * eps + c * eps**2
        m = sympy.simplify(sympy.expand_complex(s * conjugate(s)))
        n.append(sympy.simplify(6 - m))
    L0, L1, L2 = (sympy.sqrt(n[0] * n[1]), sympy.sqrt(n[1] * n[2]),
                  sympy.sqrt(n[0] * n[2]))
    # Triangle L0 chi0 + L1 chi1 + L2 chi2 = 0 with chi0 = 1 (cosine rule):
    re_chi2 = sympy.simplify((L1**2 - L0**2 - L2**2) / (2 * L0 * L2))
    chi2 = re_chi2 + I * sympy.sqrt(1 - re_chi2**2)
    chi1 = sympy.simplify((-L0 - L2 * chi2) / L1)
    prod = sympy.simplify(sympy.expand_complex(chi1 * chi2))
    cbrt = prod ** sympy.Rational(1, 3)
    psi0, psi1, psi2 = 1 / cbrt, chi1 / cbrt, chi2 / cbrt
    # Recover u_k, gauge u0 = sqrt(n0):
    u0 = sympy.sqrt(n[0])
    u1 = conjugate(L0 * psi0 / u0)
    u2 = L2 * psi2 / conjugate(u0)
    d = (u0 + u1 + u2) / 3
    e = (u0 + u1 * w**2 + u2 * w) / 3
    f = (u0 + u1 * w + u2 * w**2) / 3
    A = circulant3(a, b, c)
    B = circulant3(d, e, f)
    return two_circulant(A, B)


# ------------------------------------------------- exponent-matrix versions

import numpy as _np
from fractions import Fraction as _Fr

from .zeta import CycMat


def _lcm_den(*fracs):
    import math
    l = 1
    for f in fracs:
        l = math.lcm(l, _Fr(f).denominator)
    return l


def F6_standard_exp():
    E = _np.fromfunction(lambda j, k: j * k, (6, 6), dtype=int)
    return CycMat(6, E)


def S6_exp():
    w = 2  # exponent of omega in zeta_6: omega = zeta_6^2
    O = _np.array([
        [0, 0, 0, 0, 0, 0],
        [0, 0, 1, 1, 2, 2],
        [0, 1, 0, 2, 2, 1],
        [0, 1, 2, 0, 1, 2],
        [0, 2, 2, 1, 0, 1],
        [0, 2, 1, 2, 1, 0]], dtype=int)
    return CycMat(6, w * O % 6)


def F6ab_exp(a: _Fr, b: _Fr):
    """Dephased Fourier family F6(a,b) with rational a, b (review Eq. 7.15)."""
    a, b = _Fr(a), _Fr(b)
    N = _lcm_den(a, b, _Fr(1, 6))
    x = int(a * N)  # exponent of e^{2 pi i a} over zeta_N
    y = int(b * N)
    w = N // 3     # omega
    h = N // 2     # -1
    E = [
        [0, 0, 0, 0, 0, 0],
        [0, 2*w + x + h, w, x + h, 2*w, w + x + h],
        [0, w + y, 2*w, y, w, 2*w + y],
        [0, h, 0, h, 0, h],
        [0, 2*w + x, w, x, 2*w, w + x],
        [0, w + y + h, 2*w, y + h, w, 2*w + y + h]]
    return CycMat(N, _np.array(E) % N)


def dita_exp(c1: _Fr, c2: _Fr):
    """Dita block [[F3, Z F3], [F3, -Z F3]], Z = diag(1, e^{2pi i c1}, e^{2pi i c2})."""
    c1, c2 = _Fr(c1), _Fr(c2)
    N = _lcm_den(c1, c2, _Fr(1, 6))
    w = N // 3
    h = N // 2
    z1 = int(c1 * N)
    z2 = int(c2 * N)
    F3e = _np.array([[0, 0, 0], [0, w, 2*w], [0, 2*w, w]], dtype=int)
    Z = _np.array([0, z1, z2], dtype=int)
    top = _np.hstack([F3e, F3e + Z[:, None]])
    bot = _np.hstack([F3e, F3e + Z[:, None] + h])
    return CycMat(N, _np.vstack([top, bot]) % N)


def chirp_exp():
    E = _np.fromfunction(lambda j, k: (j - k) ** 2, (6, 6), dtype=int)
    return CycMat(12, E % 12)
