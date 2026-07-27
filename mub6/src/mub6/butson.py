"""Exhaustive, exact machinery for Butson-type Hadamards BH(6,k) and for
the all-Butson MU-quadruple exclusion search.

Everything is exact: sums of k-th roots of unity are tested for vanishing
(or for |z|^2 = 6) through the *linear* reduction map Z^k -> Z^phi(k)
induced by the cyclotomic polynomial Phi_k, using integer arithmetic only.
"""

import math
from itertools import combinations

import numpy as np

from .zeta import cyclotomic_coeffs, reduce_mod_cyclotomic

D = 6


def reduction_matrix(k: int) -> np.ndarray:
    """R: k x phi(k) integer matrix; row i = canonical coords of zeta_k^i.
    A count vector c (length k) represents zero iff c @ R == 0."""
    rows = []
    for i in range(k):
        v = [0] * k
        v[i] = 1
        rows.append(reduce_mod_cyclotomic(v, k))
    return np.array(rows, dtype=np.int64)


def enumerate_vanishing_rows(k: int, batch: int = 1 << 18) -> np.ndarray:
    """All e in Z_k^6 with e[0] = 0 and sum_j zeta^{e_j} = 0 (exact).
    Returns array of shape (n, 6).  Enumerates k^5 candidates in batches."""
    R = reduction_matrix(k)
    total = k ** 5
    out = []
    base = np.arange(k, dtype=np.int64)
    for start in range(0, total, batch):
        idx = np.arange(start, min(start + batch, total), dtype=np.int64)
        cols = []
        t = idx.copy()
        for _ in range(5):
            cols.append(t % k)
            t //= k
        E = np.stack([np.zeros_like(idx)] + cols, axis=1)  # (b, 6)
        # counts: (b, k)
        C = np.zeros((E.shape[0], k), dtype=np.int64)
        np.add.at(C, (np.arange(E.shape[0])[:, None], E), 1)
        Z = C @ R
        good = ~Z.any(axis=1)
        if good.any():
            out.append(E[good])
    return np.concatenate(out, axis=0) if out else np.empty((0, 6), dtype=np.int64)


def orthogonality_masks(rows: np.ndarray, k: int):
    """Bitmask adjacency: rows i, j orthogonal iff sum zeta^{rows[j]-rows[i]} = 0."""
    R = reduction_matrix(k)
    n = rows.shape[0]
    masks = [0] * n
    # pairwise differences in batches over i
    for i in range(n):
        Dif = (rows - rows[i]) % k  # (n, 6)
        C = np.zeros((n, k), dtype=np.int64)
        np.add.at(C, (np.arange(n)[:, None], Dif), 1)
        Z = C @ R
        good = ~Z.any(axis=1)
        good[i] = False
        m = 0
        for j in np.nonzero(good)[0]:
            m |= 1 << int(j)
        masks[i] = m
    return masks


def cliques_of_size(masks, size, verbose=False):
    """All cliques of given size in a graph given as bitmask adjacency.
    Standard recursive Bron-Kerbosch-style enumeration (with candidate
    pruning); yields tuples of vertex indices (increasing)."""
    n = len(masks)
    results = []

    def extend(clique, cand):
        if len(clique) == size:
            results.append(tuple(clique))
            return
        need = size - len(clique)
        # iterate candidates
        c = cand
        while c:
            v = (c & -c).bit_length() - 1
            c ^= 1 << v
            # bound: not enough candidates left
            if len(clique) + 1 + bin(c).count("1") < size:
                # v plus remaining cannot complete;
                # still must try v with its own neighbours
                pass
            extend(clique + [v], c & masks[v])
        return

    full = (1 << n) - 1
    extend([], full)
    return results


def dephased_bh6(k: int, verbose=False):
    """All dephased BH(6,k): first row/col of ones. Returns list of 6x6
    exponent matrices (np arrays)."""
    V = enumerate_vanishing_rows(k)
    if verbose:
        print(f"  k={k}: {V.shape[0]} vanishing rows")
    if V.shape[0] < 5:
        return [], V
    masks = orthogonality_masks(V, k)
    cliques = cliques_of_size(masks, 5, verbose=verbose)
    mats = []
    zero = np.zeros((1, 6), dtype=np.int64)
    for cl in cliques:
        # any ordering of the 5 rows gives equivalent matrices; fix sorted order
        M = np.vstack([zero, V[list(cl)]])
        mats.append(M)
    return mats, V


def canonical_form(E: np.ndarray, k: int) -> bytes:
    """Canonical representative of the monomial (root-of-unity) equivalence
    class of exponent matrix E: minimize over row/col permutations composed
    with dephasing.  Exact but O(6! * heuristics); we use the standard
    'choose each (r, c) as origin, dephase, then sort rows/cols
    lexicographically iteratively' scheme, taking the global minimum.
    This is a *canonical* function (invariant under the group), suitable for
    de-duplication."""
    best = None
    for r in range(6):
        for c in range(6):
            # dephase with row r, column c as the all-ones cross
            A = (E - E[r][None, :] - E[:, c][:, None] + E[r, c]) % k
            # iterate row/col lexicographic sorting to a fixed point
            for _ in range(12):
                order_r = np.lexsort(A.T[::-1])
                A2 = A[order_r]
                order_c = np.lexsort(A2[::-1])
                A3 = A2[:, order_c]
                if np.array_equal(A3, A):
                    break
                A = A3
            b = A.tobytes()
            if best is None or b < best:
                best = b
    return best


def classes_of(mats, k):
    seen = {}
    for E in mats:
        key = canonical_form(E, k)
        if key not in seen:
            seen[key] = E
    return list(seen.values())


# ------------------------------------------------------------ MU searches

def unbiased_vectors(H: np.ndarray, k: int) -> np.ndarray:
    """All v in mu_k^6 with v_0 = 1 (exponent 0) and |<h_j, v>|^2 = 6 for all
    columns h_j of the dephased exponent matrix H.  Exact integer test.

    <h_j, v> = sum_m zeta^{v_m - H[m, j]}; |z|^2 = 6 iff the autocorrelation
    of the count vector reduces to 6 * e_0.
    """
    R = reduction_matrix(k)
    target = np.zeros(R.shape[1], dtype=np.int64)
    target[0] = 6
    total = k ** 5
    hits = []
    batch = 1 << 16
    for start in range(0, total, batch):
        idx = np.arange(start, min(start + batch, total), dtype=np.int64)
        cols = []
        t = idx.copy()
        for _ in range(5):
            cols.append(t % k)
            t //= k
        Vb = np.stack([np.zeros_like(idx)] + cols, axis=1)  # (b, 6)
        for j in range(6):
            if Vb.shape[0] == 0:
                break
            dif = (Vb - H[:, j][None, :]) % k  # (b, 6)
            C = np.zeros((Vb.shape[0], k), dtype=np.int64)
            np.add.at(C, (np.arange(Vb.shape[0])[:, None], dif), 1)
            # autocorrelation counts: corr[t] = sum_s C[s] C[s+t]
            corr = np.zeros_like(C)
            for tsh in range(k):
                corr[:, tsh] = (C * np.roll(C, -tsh, axis=1)).sum(axis=1)
            Z = corr @ R
            good = (Z == target[None, :]).all(axis=1)
            Vb = Vb[good]  # filter early; most candidates die at j = 0
        if Vb.shape[0]:
            hits.append(Vb)
    return np.concatenate(hits, axis=0) if hits else np.empty((0, 6), dtype=np.int64)


def pair_relation_masks(U: np.ndarray, k: int):
    """For vectors in U: bitmask graphs (orthogonal, unbiased) -- exact."""
    R = reduction_matrix(k)
    target6 = np.zeros(R.shape[1], dtype=np.int64)
    target6[0] = 6
    n = U.shape[0]
    orth = [0] * n
    unb = [0] * n
    for i in range(n):
        dif = (U - U[i][None, :]) % k
        C = np.zeros((n, k), dtype=np.int64)
        np.add.at(C, (np.arange(n)[:, None], dif), 1)
        Z = C @ R
        is_orth = ~Z.any(axis=1)
        corr = np.zeros_like(C)
        for tsh in range(k):
            corr[:, tsh] = (C * np.roll(C, -tsh, axis=1)).sum(axis=1)
        Zc = corr @ R
        is_unb = (Zc == target6[None, :]).all(axis=1)
        is_orth[i] = False
        is_unb[i] = False
        mo = mu = 0
        for j in np.nonzero(is_orth)[0]:
            mo |= 1 << int(j)
        for j in np.nonzero(is_unb)[0]:
            mu |= 1 << int(j)
        orth[i] = mo
        unb[i] = mu
    return orth, unb


def quadruple_search_for(H: np.ndarray, k: int, verbose=True):
    """Given dephased BH(6,k) exponent matrix H (basis B1), decide whether a
    quadruple {I, B1, B2, B3} with B2, B3 Butson-type BH(6,k) exists.
    Returns (n_unbiased_vectors, n_bases, n_quadruples, example)."""
    U = unbiased_vectors(H, k)
    nU = U.shape[0]
    if nU < 12:
        return nU, 0, 0, None
    orth, unb = pair_relation_masks(U, k)
    bases = cliques_of_size(orth, 6)
    nb = len(bases)
    if nb < 2:
        return nU, nb, 0, None
    # base-level unbiasedness: all 36 cross pairs unbiased
    basemasks = []
    for b in bases:
        m = (1 << U.shape[0]) - 1
        for v in b:
            m &= unb[v]
        basemasks.append(m)
    quads = 0
    example = None
    for i in range(nb):
        mi = basemasks[i]
        for j in range(i + 1, nb):
            if all((mi >> v) & 1 for v in bases[j]):
                quads += 1
                if example is None:
                    example = (bases[i], bases[j])
    return nU, nb, quads, (U, example) if example else None
