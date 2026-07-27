"""Exact test of Conjecture 2 of Matolcsi-et-al (arXiv:2503.14752,
"Triplets of Mutually Unbiased Bases") on the exact MUB triple
{I, F6, chirp} in dimension six.

For the triplet (X1, X2, X3) with transition Hadamards
H1 = sqrt6 X1* X2, H2 = sqrt6 X2* X3, H3 = sqrt6 X3* X1, the conjecture
asserts (gamma1 = (1,1,1,-1,-1,-1), gamma2 = (3,3,3,-3,-3,-3), all perms pi):

  (a) G_{Hj}(pi(gamma1)) = 0 for all j = 1,2,3;
  (b) G_{Hj}(pi(gamma2)) = 0 for at least two of the three j.

Here g_H(gamma) = sum_k prod_j H[j,k]^{gamma_j} and G = |g|^2.  For our
triple, entries of Hj are z/sqrt6 with z in Z[zeta12]; since sum(gamma) = 0
the sqrt6 factors cancel up to a known power of 6, and negative powers use
z^{-1} = conj(z)/6.  All computations below are exact in Z[zeta12].
"""

import sys, os
from itertools import combinations

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
from mub6 import catalogue as cat
from mub6.zeta import reduce_mod_cyclotomic

N = 12


def vec_of_zeta(e):
    v = [0] * N
    v[e % N] += 1
    return v


def mul(a, b):
    out = [0] * N
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[(i + j) % N] += ai * bj
    return out


def conj(a):
    out = [0] * N
    for i, ai in enumerate(a):
        out[(-i) % N] += ai
    return out


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def is_zero(a):
    return all(c == 0 for c in reduce_mod_cyclotomic(a, N))


def matmul_dag(A, B):
    """(A^dag B)_{jk} entries as Z[zeta12] vectors, for exponent matrices."""
    out = [[None] * 6 for _ in range(6)]
    for j in range(6):
        for k in range(6):
            s = [0] * N
            for m in range(6):
                s = add(s, vec_of_zeta(int(B.exps[m, k]) - int(A.exps[m, j])))
            out[j][k] = s
    return out


def exps_to_vecs(M):
    return [[vec_of_zeta(int(M.exps[j, k])) for k in range(6)] for j in range(6)]


def g_of(Hv, signs, power):
    """g_H(gamma) with gamma_j = +power (j in signs) else -power.
    Entries Hv[j][k] are Z[zeta12] vectors representing sqrt6 * H[j,k].
    Since sum gamma = 0, g = (1/6^{3*power}) sum_k prod_j t_{jk} where
    t = z^power for +, conj(z)^power for - (using z^{-1} = conj(z)/6).
    Returns (S, e) with g = S / 6^e, S in Z[zeta12]."""
    total = [0] * N
    for k in range(6):
        prod = vec_of_zeta(0)
        for j in range(6):
            z = Hv[j][k]
            t = z if j in signs else conj(z)
            for _ in range(power):
                prod = mul(prod, t)
        total = add(total, prod)
    return total, 3 * power  # g = total / 6^{3*power}


def G_is_zero(Hv, signs, power):
    S, e = g_of(Hv, signs, power)
    return is_zero(S)


def main():
    F = cat.F6_standard_exp().promote(12)
    C = cat.chirp_exp()
    # X1 = I, X2 = F/sqrt6, X3 = C/sqrt6.
    # H1 = sqrt6 X1^dag X2 = F  (exponent matrix; sqrt6*H entries = 6^{1/2}...)
    # We uniformly represent sqrt6*Hj entries as Z[zeta12] elements OF NORM
    # sqrt6 * unimodular... To keep one convention: represent
    # Zj := 6 Xa^dag Xb  (entries of modulus sqrt6):
    #   Z1 = sqrt6 * F/sqrt6 * ... -- concretely:
    # Z1 = F (entries modulus 1) * sqrt6? Instead:  use
    #   W1 = F exponent matrix -> entries z with |z| = 1; but the conjecture's
    # G-values are phase-product sums; scaling H by c>0 scales g by c^0 = 1
    # (sum gamma = 0), so we may use ANY positive multiple of each Hj.
    # Use A^dag B with A, B the unnormalized exponent matrices:
    #   H2 ~ F^dag C (entries modulus 6/sqrt6*? = sqrt6 * sqrt6 = 6/..):
    # (F/sqrt6)^dag (C/sqrt6) * sqrt6 = F^dag C / sqrt6^1... any positive
    # scalar works, so entries F^dag C (in Z[zeta12]) are fine, using
    # z^{-1} -> conj(z)/|z|^2 with |z|^2 = 6 exactly (entries of transition
    # Hadamards scaled by sqrt6 have modulus sqrt6, |z|^2 = 6).
    H1v = exps_to_vecs(F)              # entries unimodular
    H2v = matmul_dag(F, C)             # entries of modulus sqrt6 (scaling ok)
    # H3 = sqrt6 X3^dag X1 = C^dag (unimodular entries):
    H3v = exps_to_vecs(cat.chirp_exp())
    H3v = [[conj(H3v[k][j]) for k in range(6)] for j in range(6)]  # C^dag

    sets3 = list(combinations(range(6), 3))
    for name, Hv, unim in [("H1=F6", H1v, True),
                           ("H2=F^dag C", H2v, False),
                           ("H3=C^dag", H3v, True)]:
        z1 = all(G_is_zero(Hv, set(s), 1) for s in sets3)
        z2 = all(G_is_zero(Hv, set(s), 3) for s in sets3)
        cnt2 = sum(0 if G_is_zero(Hv, set(s), 3) else 1 for s in sets3)
        print(f"{name}: G(gamma1-orbit) all zero: {z1}; "
              f"G(gamma2-orbit) all zero: {z2} (nonzero count {cnt2}/20)",
              flush=True)


if __name__ == "__main__":
    main()
