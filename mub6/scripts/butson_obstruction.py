"""Theorem A: cyclotomic norm obstruction for unbiased Butson-type bases.

If H1, H2 in BH(6,k) (entries k-th roots of unity) define unbiased bases
H1/sqrt(6), H2/sqrt(6), then every entry of G = H1^dag H2 is a sum of six
k-th roots of unity with |G_ij|^2 = 6 exactly.  Hence a *necessary* condition
is that the set

    N6(k) = { z = sum of six k-th roots of unity : z * conj(z) = 6 }

is nonempty.  This script decides N6(k) = empty/nonempty for each k by exact
enumeration in Z[zeta_k] (multisets of six k-th roots up to a global rotation,
which leaves |z|^2 invariant).  It also evaluates the ideal-theoretic
criterion for solvability of z*conj(z) = 6 in Z[zeta_k]:

    For p in {2, 3}: if some power of p is congruent to -1 modulo the
    p-free part m of k (p "self-conjugate mod m"), then every prime of
    Z[zeta_k] above p is fixed by complex conjugation, so v_P(z conj(z)) is
    even; since v_P(6) = e_P(p) = phi(p^{v_p(k)}), a solution forces
    phi(p^{v_p(k)}) to be even.  Thus, if p is self-conjugate mod m AND
    phi(p^{v_p(k)}) is odd (i.e. p^{v_p(k)} in {1, 2}), no z with
    z conj(z) = 6 exists in Z[zeta_k] at all.

The enumeration is stronger per-k (it also uses the six-term-sum structure);
the ideal criterion proves the infinite statement and cross-validates.
"""

import sys, os, json
from itertools import combinations_with_replacement

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import sympy

from mub6.zeta import norm_of_root_sum, integer_vec

KMAX = 36


def n6_examples(k, max_examples=3):
    """Exact enumeration of sums of six k-th roots with |z|^2 = 6.
    Up to global rotation we may assume one exponent is 0."""
    target = integer_vec(k, 6)
    found = []
    count = 0
    for rest in combinations_with_replacement(range(k), 5):
        exps = (0,) + rest
        if norm_of_root_sum(k, exps) == target:
            count += 1
            if len(found) < max_examples:
                found.append(exps)
    return count, found


def self_conjugate(p, m):
    """True iff p^j = -1 (mod m) for some j >= 0 (with m > 2)."""
    if m <= 2:
        return True  # -1 == 1 mod m; conjugation is trivial on Q(zeta_m)
    x = p % m
    seen = set()
    while x not in seen:
        seen.add(x)
        if x == m - 1:
            return True
        x = (x * p) % m
    return False


def ideal_obstruction(k):
    """Returns list of primes p in {2,3} for which the ideal-theoretic
    argument forbids z*conj(z) = 6 in Z[zeta_k]."""
    obstructed = []
    for p in (2, 3):
        v = 0
        kk = k
        while kk % p == 0:
            kk //= p
            v += 1
        m = kk  # p-free part
        e = sympy.totient(p**v)  # ramification index of p in Q(zeta_k)
        if self_conjugate(p, m) and e % 2 == 1:
            obstructed.append(p)
    return obstructed


def main():
    rows = []
    print(f"{'k':>3} | ideal obstruction (p) | N6(k) count | example exponents")
    print("-" * 78)
    for k in range(1, KMAX + 1):
        obs = ideal_obstruction(k)
        cnt, ex = n6_examples(k)
        rows.append({"k": k, "ideal_obstruction_primes": obs,
                     "n6_count": cnt, "examples": ex})
        exs = "; ".join(str(e) for e in ex) if ex else "-"
        print(f"{k:>3} | {str(obs) if obs else 'none':>21} | {cnt:>11} | {exs}",
              flush=True)
        # Consistency: ideal obstruction must imply empty enumeration.
        assert not (obs and cnt > 0), f"contradiction at k={k}"
    outp = os.path.join(os.path.dirname(__file__), "..", "results",
                        "butson_obstruction.json")
    with open(outp, "w") as fh:
        json.dump(rows, fh, indent=1)
    print("\nk with N6(k) empty (unbiased BH(6,k) pairs impossible):")
    print([r["k"] for r in rows if r["n6_count"] == 0])
    print("k with N6(k) nonempty (norm condition satisfiable):")
    print([r["k"] for r in rows if r["n6_count"] > 0])


if __name__ == "__main__":
    main()
